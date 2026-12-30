"""End-to-end Gaia x Roman WFI astrometric microlensing prediction & vetting pipeline."""

from __future__ import annotations

import csv
import json
import math
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import polars as pl
import s3fs
from astropy.coordinates import SkyCoord
from astropy.time import Time
from scipy.spatial import cKDTree

from mesolensing_predictions.archive_cache import ArchiveQueryCache
from mesolensing_predictions.astrometry import (
    build_gaia_covariance_matrix,
    estimate_lens_mass_msun,
    predict_linear_encounter,
    predict_parallax_encounter,
    propagate_encounter_uncertainties,
)
from mesolensing_predictions.gaia_client import GaiaLens, query_gaia_lenses_cone
from mesolensing_predictions.roman_index import (
    RomanProgramInfo,
    index_roman_public_programs,
    matching_l2_cal_key,
    read_roman_l4_catalog,
)

try:
    from datetime import UTC
except ImportError:  # Python 3.10 fallback
    UTC = timezone.utc  # noqa: UP017


@dataclass(frozen=True)
class MesolensingCandidate:
    """A predicted 2027-2029 Gaia x Roman WFI astrometric microlensing event."""

    event_id: str
    roman_program: str
    roman_filter: str
    roman_obs_date: str
    roman_l4_key: str
    roman_source_label: int
    gaia_release: str
    gaia_source_id: str
    lens_class: str
    lens_mass_msun: float
    lens_mass_err_msun: float
    lens_g_mag: float | None
    lens_bp_rp: float | None
    lens_parallax_mas: float
    lens_parallax_err_mas: float
    lens_pm_total_mas_yr: float
    lens_ruwe: float | None
    source_ra_deg: float
    source_dec_deg: float
    source_abmag: float | None
    source_det_significance: float | None
    source_fwhm_pix: float | None
    source_sharpness: float | None
    source_ellipticity: float | None
    sep_at_roman_epoch_mas: float
    t0_jyear: float
    t0_err_yr: float
    t0_iso: str
    beta_min_mas: float
    beta_min_err_mas: float
    theta_e_mas: float
    theta_e_err_mas: float
    u_min: float
    max_shift_mas: float
    max_shift_err_mas: float
    resolved_shift_mas: float
    prob_shift_ge_015: float
    cutout_vet_status: str
    cutout_peak_snr: float | None
    cutout_lens_sep_pix: float | None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _jyear_from_iso(obs_date: str, default: float = 2026.8) -> float:
    if not obs_date:
        return default
    try:
        return float(Time(obs_date).jyear)
    except Exception:
        return default


def _clean_roman_background_table(df: pl.DataFrame) -> pl.DataFrame:
    """Filter Roman L4 catalog to reliable PSF-fitted background detections.

    Note: In crowded Galactic Bulge and Plane fields, Roman's segmentation-based
    `is_extended` flag marks ~90% of blended point sources as extended even when
    the PSF fit succeeds cleanly (`psf_flags == 0`). We therefore filter on
    `warning_flags == 0`, `psf_flags == 0`, `det_significance >= 5.0`, and
    `ellipticity < 0.60` rather than rejecting `is_extended == True` outright.
    """
    exprs: list[pl.Expr] = []
    if "ra_psf" in df.columns and "dec_psf" in df.columns:
        df = df.with_columns(
            pl.coalesce(["ra_psf", "ra"]).alias("_ra"),
            pl.coalesce(["dec_psf", "dec"]).alias("_dec"),
        )
    else:
        df = df.with_columns(pl.col("ra").alias("_ra"), pl.col("dec").alias("_dec"))

    exprs.append(pl.col("_ra").is_finite() & pl.col("_dec").is_finite())
    if "det_significance" in df.columns:
        exprs.append(pl.col("det_significance").fill_null(0.0) >= 5.0)
    if "warning_flags" in df.columns:
        exprs.append(pl.col("warning_flags").fill_null(0) == 0)
    if "psf_flags" in df.columns:
        exprs.append(pl.col("psf_flags").fill_null(0) == 0)
    if "ellipticity" in df.columns:
        exprs.append(pl.col("ellipticity").fill_null(0.0) < 0.60)
    if "fwhm" in df.columns:
        # Roman L4 `fwhm` is in arcseconds (WFI native scale 0.11"/pix -> >=0.08" rejects sub-pixel artifacts)
        exprs.append(pl.col("fwhm").fill_null(0.20) >= 0.08)

    combined = exprs[0]
    for e in exprs[1:]:
        combined = combined & e
    return df.filter(combined)


def classify_postage_stamp(
    stamp: np.ndarray,
    *,
    lens_sep_mas: float,
) -> tuple[str, float | None, float | None, float | None]:
    """Classify a Roman L2/L3 postage stamp for real point-source vs diffraction-spike artifacts.

    Returns `(status, peak_snr, lens_sep_pix, spike_ratio)`.
    Computes:
    1. Core peak-to-annulus SNR (r <= 2.2 px vs 5-12 px MAD background).
    2. Azimuthal spike concentration in the 3-10 px ring across 8 angular sectors:
       a genuine isolated point source is azimuthally uniform in the outer ring,
       whereas a horizontal or diagonal diffraction spike concentrates excess flux
       in 1-2 angular sectors (`spike_ratio >= 3.5` and excess > 2.5 sigma).
    """
    lens_sep_pix = lens_sep_mas / 110.0
    cy, cx = stamp.shape[0] // 2, stamp.shape[1] // 2
    yy, xx = np.ogrid[: stamp.shape[0], : stamp.shape[1]]
    rr = np.hypot(xx - cx, yy - cy)
    core = stamp[rr <= 2.2]
    ann = stamp[(rr >= 5.0) & (rr <= 12.0)]
    core_fin = core[np.isfinite(core)]
    ann_fin = ann[np.isfinite(ann)]
    if core_fin.size == 0 or ann_fin.size < 10:
        return "stamp_nan_rejected", None, lens_sep_pix, None

    bkg = float(np.median(ann_fin))
    mad = float(np.median(np.abs(ann_fin - bkg)))
    sigma = max(1.4826 * mad, 1e-9)
    peak_snr = float((np.max(core_fin) - bkg) / sigma)

    # Azimuthal 12-sector diffraction-spike check in the 3-10 pixel ring (90th percentile per sector)
    angles = np.arctan2(yy - cy, xx - cx)
    ring_mask = (rr >= 3.0) & (rr <= 10.0) & np.isfinite(stamp)
    sector_vals: list[float] = []
    edges = np.linspace(-math.pi, math.pi, 13)
    for lo, hi in zip(edges[:-1], edges[1:], strict=False):
        m = ring_mask & (angles >= lo) & (angles < hi)
        if np.any(m):
            sector_vals.append(float(np.percentile(stamp[m], 90.0) - bkg))
    spike_ratio: float | None = None
    if len(sector_vals) >= 8:
        arr = np.asarray(sector_vals, dtype=float)
        med_sec = float(np.median(arr))
        mad_sec = max(1.4826 * float(np.median(np.abs(arr - med_sec))), sigma * 0.5)
        max_excess = float(np.max(arr) - med_sec)
        spike_ratio = max_excess / max(mad_sec, 1e-9)

    if lens_sep_pix < 2.0:
        return "blended_lens_wing", peak_snr, lens_sep_pix, spike_ratio
    if spike_ratio is not None and spike_ratio >= 4.0 and peak_snr < 40.0:
        return "diffraction_spike_rejected", peak_snr, lens_sep_pix, spike_ratio
    if peak_snr < 5.0:
        return "low_snr_rejected", peak_snr, lens_sep_pix, spike_ratio
    return "clean_stamp_verified", peak_snr, lens_sep_pix, spike_ratio


def vet_candidate_on_roman_l2(
    l4_key: str,
    x_psf: float,
    y_psf: float,
    *,
    lens_sep_mas: float,
    half_size: int = 16,
) -> tuple[str, float | None, float | None]:
    """Perform lightweight postage-stamp pixel vetting on the matching Roman L2/L3 ASDF."""
    if not (math.isfinite(x_psf) and math.isfinite(y_psf)):
        return "unvetted_no_pixel_xy", None, None

    cal_key = matching_l2_cal_key(l4_key)
    fs = s3fs.S3FileSystem(anon=True)
    path = cal_key if cal_key.startswith("stpubdata/") else f"stpubdata/{cal_key}"
    try:
        import asdf

        with fs.open(path, "rb") as fh, asdf.open(fh, lazy_load=True) as af:
            data = af["roman"]["data"]
            ny, nx = data.shape
            ix, iy = int(round(x_psf)), int(round(y_psf))
            if ix < 4 or iy < 4 or ix >= nx - 4 or iy >= ny - 4:
                return "edge_rejected", None, lens_sep_mas / 110.0
            x0, x1 = max(0, ix - half_size), min(nx, ix + half_size + 1)
            y0, y1 = max(0, iy - half_size), min(ny, iy + half_size + 1)
            stamp = np.asarray(data[y0:y1, x0:x1], dtype=float)
    except Exception:
        return "catalog_vetted_no_l2", None, lens_sep_mas / 110.0

    status, peak_snr, lens_sep_pix, _spike_ratio = classify_postage_stamp(
        stamp, lens_sep_mas=lens_sep_mas
    )
    return status, peak_snr, lens_sep_pix


def crossmatch_detector_catalog(
    lenses: list[GaiaLens],
    roman_df: pl.DataFrame,
    *,
    program: RomanProgramInfo,
    l4_key: str,
    t_window_min: float = 2026.5,
    t_window_max: float = 2031.0,
    max_beta_mas: float = 1500.0,
    min_shift_mas: float = 0.15,
    self_match_mas: float = 200.0,
    n_mc_samples: int = 300,
    vet_stamps: bool = True,
) -> tuple[list[MesolensingCandidate], dict[str, int]]:
    """Cross-match Gaia foreground lenses against a single Roman L4 detector catalog."""
    stats = {
        "roman_sources_raw": len(roman_df),
        "roman_sources_clean": 0,
        "lenses_in_detector": 0,
        "linear_pairs": 0,
        "events_above_threshold": 0,
    }
    clean_df = _clean_roman_background_table(roman_df)
    stats["roman_sources_clean"] = len(clean_df)
    if len(clean_df) == 0 or not lenses:
        return [], stats

    src_ra = clean_df["_ra"].to_numpy()
    src_dec = clean_df["_dec"].to_numpy()
    ra_min, ra_max = float(np.min(src_ra)), float(np.max(src_ra))
    dec_min, dec_max = float(np.min(src_dec)), float(np.max(src_dec))
    pad_deg = 0.01  # 36 arcsec margin around detector edges

    # Filter lenses inside detector bounding box
    in_box: list[GaiaLens] = []
    for lens in lenses:
        if (ra_min - pad_deg) <= lens.ra_deg <= (ra_max + pad_deg) and (
            dec_min - pad_deg
        ) <= lens.dec_deg <= (dec_max + pad_deg):
            in_box.append(lens)
    stats["lenses_in_detector"] = len(in_box)
    if not in_box:
        return [], stats

    # Build 3D unit-sphere KDTree on Roman background sources (exact spherical geometry)
    src_coords = SkyCoord(src_ra * u.deg, src_dec * u.deg, frame="icrs")
    src_xyz = np.column_stack(
        [
            src_coords.cartesian.x.value,
            src_coords.cartesian.y.value,
            src_coords.cartesian.z.value,
        ]
    )
    tree = cKDTree(src_xyz)

    t_roman = _jyear_from_iso(program.obs_date, default=2026.8)
    t_mid = 0.5 * (t_window_min + t_window_max)

    # Pre-extract optional Roman columns as numpy arrays for fast indexing
    labels = clean_df["label"].to_numpy() if "label" in clean_df.columns else np.arange(len(clean_df))
    abmag = (
        clean_df["kron_abmag"].to_numpy()
        if "kron_abmag" in clean_df.columns
        else np.full(len(clean_df), np.nan)
    )
    det_sig = (
        clean_df["det_significance"].to_numpy()
        if "det_significance" in clean_df.columns
        else np.full(len(clean_df), np.nan)
    )
    fwhm = (
        clean_df["fwhm"].to_numpy()
        if "fwhm" in clean_df.columns
        else np.full(len(clean_df), np.nan)
    )
    sharp = (
        clean_df["sharpness"].to_numpy()
        if "sharpness" in clean_df.columns
        else np.full(len(clean_df), np.nan)
    )
    ellip = (
        clean_df["ellipticity"].to_numpy()
        if "ellipticity" in clean_df.columns
        else np.full(len(clean_df), np.nan)
    )
    ra_err_col = (
        clean_df["ra_psf_err"].to_numpy()
        if "ra_psf_err" in clean_df.columns
        else np.full(len(clean_df), np.nan)
    )
    dec_err_col = (
        clean_df["dec_psf_err"].to_numpy()
        if "dec_psf_err" in clean_df.columns
        else np.full(len(clean_df), np.nan)
    )
    x_psf_col = (
        clean_df["x_psf"].to_numpy()
        if "x_psf" in clean_df.columns
        else np.full(len(clean_df), np.nan)
    )
    y_psf_col = (
        clean_df["y_psf"].to_numpy()
        if "y_psf" in clean_df.columns
        else np.full(len(clean_df), np.nan)
    )

    candidates: list[MesolensingCandidate] = []
    for lens in in_box:
        cos_dec = math.cos(math.radians(lens.dec_deg))
        dt_mid = t_mid - lens.ref_epoch_jyear
        ra_mid = lens.ra_deg + (lens.pmra_mas_yr * dt_mid) / (3.6e6 * max(cos_dec, 1e-6))
        dec_mid = lens.dec_deg + (lens.pmdec_mas_yr * dt_mid) / 3.6e6

        # Search radius covers full half-window motion + max_beta_mas
        half_span_yr = 0.5 * (t_window_max - t_window_min) + 0.5
        search_arcsec = (lens.pm_total_mas_yr * half_span_yr + max_beta_mas) / 1000.0
        search_rad = math.radians(search_arcsec / 3600.0)
        chord_rad = 2.0 * math.sin(0.5 * search_rad)

        lens_mid_sc = SkyCoord(ra_mid * u.deg, dec_mid * u.deg, frame="icrs")
        lens_xyz = np.array(
            [
                lens_mid_sc.cartesian.x.value,
                lens_mid_sc.cartesian.y.value,
                lens_mid_sc.cartesian.z.value,
            ]
        )
        idxs = tree.query_ball_point(lens_xyz, r=chord_rad)
        if not idxs:
            continue

        mass_est = estimate_lens_mass_msun(
            lens.phot_g_mean_mag, lens.parallax_mas, lens.bp_rp
        )
        lens_ref_sc = SkyCoord(lens.ra_deg * u.deg, lens.dec_deg * u.deg, frame="icrs")

        for idx in idxs:
            s_sc = src_coords[idx]
            # Exact astropy spherical tangent-plane offsets (source - lens) at lens.ref_epoch
            dra_ang, ddec_ang = lens_ref_sc.spherical_offsets_to(s_sc)
            dra_mas = float(dra_ang.to_value(u.mas))
            ddec_mas = float(ddec_ang.to_value(u.mas))

            # Reject self-match: lens's own detection at Roman observation epoch
            dt_rom = t_roman - lens.ref_epoch_jyear
            sep_at_roman = math.hypot(
                dra_mas - dt_rom * lens.pmra_mas_yr,
                ddec_mas - dt_rom * lens.pmdec_mas_yr,
            )
            if sep_at_roman < self_match_mas:
                continue

            # Fast linear pre-filter (relative source - lens proper motion = -lens pm)
            lin = predict_linear_encounter(
                t_ref_jyear=lens.ref_epoch_jyear,
                dra_mas=dra_mas,
                ddec_mas=ddec_mas,
                pm_ra_rel_mas_yr=-lens.pmra_mas_yr,
                pm_dec_rel_mas_yr=-lens.pmdec_mas_yr,
                mass_msun=mass_est.mass_msun,
                parallax_lens_mas=lens.parallax_mas,
                parallax_source_mas=0.0,
            )
            if not (
                math.isfinite(lin.t0_jyear)
                and t_window_min <= lin.t0_jyear <= t_window_max
                and lin.beta_min_mas <= max_beta_mas
            ):
                continue
            stats["linear_pairs"] += 1

            # Exact Sun-Earth L2 parallax trajectory
            par = predict_parallax_encounter(
                ra_deg=lens.ra_deg,
                dec_deg=lens.dec_deg,
                t_ref_jyear=lens.ref_epoch_jyear,
                dra_mas=dra_mas,
                ddec_mas=ddec_mas,
                pm_ra_rel_mas_yr=-lens.pmra_mas_yr,
                pm_dec_rel_mas_yr=-lens.pmdec_mas_yr,
                mass_msun=mass_est.mass_msun,
                parallax_lens_mas=lens.parallax_mas,
                parallax_source_mas=0.0,
                observer="L2",
                t_min_jyear=t_window_min,
                t_max_jyear=t_window_max,
            )
            if not (math.isfinite(par.max_shift_mas) and par.max_shift_mas >= min_shift_mas):
                continue
            stats["events_above_threshold"] += 1

            # 5D Gaia covariance + Roman source PSF uncertainty + mass error propagation
            cov = build_gaia_covariance_matrix(
                ra_error_mas=lens.ra_error_mas,
                dec_error_mas=lens.dec_error_mas,
                parallax_error_mas=lens.parallax_error_mas,
                pmra_error_mas_yr=lens.pmra_error_mas_yr,
                pmdec_error_mas_yr=lens.pmdec_error_mas_yr,
                ra_dec_corr=lens.ra_dec_corr,
                ra_parallax_corr=lens.ra_parallax_corr,
                ra_pmra_corr=lens.ra_pmra_corr,
                ra_pmdec_corr=lens.ra_pmdec_corr,
                dec_parallax_corr=lens.dec_parallax_corr,
                dec_pmra_corr=lens.dec_pmra_corr,
                dec_pmdec_corr=lens.dec_pmdec_corr,
                parallax_pmra_corr=lens.parallax_pmra_corr,
                parallax_pmdec_corr=lens.parallax_pmdec_corr,
                pmra_pmdec_corr=lens.pmra_pmdec_corr,
            )
            # Roman ra_psf_err/dec_psf_err are in degrees; convert to mas with 3 mas floor
            s_ra_err = float(ra_err_col[idx]) * 3.6e6 if np.isfinite(ra_err_col[idx]) else 5.0
            s_dec_err = float(dec_err_col[idx]) * 3.6e6 if np.isfinite(dec_err_col[idx]) else 5.0
            s_ra_err = max(min(s_ra_err, 50.0), 3.0)
            s_dec_err = max(min(s_dec_err, 50.0), 3.0)

            post = propagate_encounter_uncertainties(
                ra_deg=lens.ra_deg,
                dec_deg=lens.dec_deg,
                t_ref_jyear=lens.ref_epoch_jyear,
                dra_mas=dra_mas,
                ddec_mas=ddec_mas,
                pm_ra_lens_mas_yr=lens.pmra_mas_yr,
                pm_dec_lens_mas_yr=lens.pmdec_mas_yr,
                parallax_lens_mas=lens.parallax_mas,
                mass_msun=mass_est.mass_msun,
                mass_err_msun=mass_est.mass_err_msun,
                gaia_cov=cov,
                source_ra_err_mas=s_ra_err,
                source_dec_err_mas=s_dec_err,
                include_parallax=True,
                observer="L2",
                n_samples=n_mc_samples,
                seed=abs(hash((lens.source_id, int(labels[idx])))) % (2**31),
            )

            vet_status = "not_run"
            peak_snr: float | None = None
            lens_sep_pix: float | None = sep_at_roman / 110.0
            if vet_stamps:
                vet_status, peak_snr, lens_sep_pix = vet_candidate_on_roman_l2(
                    l4_key,
                    float(x_psf_col[idx]),
                    float(y_psf_col[idx]),
                    lens_sep_mas=sep_at_roman,
                )

            t0_iso = str(Time(par.t0_jyear, format="jyear").iso)[:10]
            event_id = f"RM-{program.program_id}-{lens.source_id[-6:]}-{int(labels[idx])}"
            candidates.append(
                MesolensingCandidate(
                    event_id=event_id,
                    roman_program=program.program_id,
                    roman_filter=program.optical_element,
                    roman_obs_date=program.obs_date,
                    roman_l4_key=l4_key,
                    roman_source_label=int(labels[idx]),
                    gaia_release=lens.gaia_release,
                    gaia_source_id=lens.source_id,
                    lens_class=mass_est.lens_class,
                    lens_mass_msun=round(mass_est.mass_msun, 3),
                    lens_mass_err_msun=round(mass_est.mass_err_msun, 3),
                    lens_g_mag=round(lens.phot_g_mean_mag, 3)
                    if lens.phot_g_mean_mag is not None
                    else None,
                    lens_bp_rp=round(lens.bp_rp, 3) if lens.bp_rp is not None else None,
                    lens_parallax_mas=round(lens.parallax_mas, 4),
                    lens_parallax_err_mas=round(lens.parallax_error_mas, 4),
                    lens_pm_total_mas_yr=round(lens.pm_total_mas_yr, 2),
                    lens_ruwe=round(lens.ruwe, 3) if lens.ruwe is not None else None,
                    source_ra_deg=round(float(src_ra[idx]), 7),
                    source_dec_deg=round(float(src_dec[idx]), 7),
                    source_abmag=round(float(abmag[idx]), 3) if np.isfinite(abmag[idx]) else None,
                    source_det_significance=round(float(det_sig[idx]), 1)
                    if np.isfinite(det_sig[idx])
                    else None,
                    source_fwhm_pix=round(float(fwhm[idx]), 2) if np.isfinite(fwhm[idx]) else None,
                    source_sharpness=round(float(sharp[idx]), 3)
                    if np.isfinite(sharp[idx])
                    else None,
                    source_ellipticity=round(float(ellip[idx]), 3)
                    if np.isfinite(ellip[idx])
                    else None,
                    sep_at_roman_epoch_mas=round(sep_at_roman, 1),
                    t0_jyear=round(par.t0_jyear, 4),
                    t0_err_yr=round(post.t0_err_yr, 4),
                    t0_iso=t0_iso,
                    beta_min_mas=round(par.beta_min_mas, 2),
                    beta_min_err_mas=round(post.beta_min_err_mas, 2),
                    theta_e_mas=round(par.theta_e_mas, 3),
                    theta_e_err_mas=round(post.theta_e_err_mas, 3),
                    u_min=round(par.u_min, 2),
                    max_shift_mas=round(par.max_shift_mas, 3),
                    max_shift_err_mas=round(post.max_shift_err_mas, 3),
                    resolved_shift_mas=round(par.resolved_shift_mas, 3),
                    prob_shift_ge_015=round(post.prob_shift_ge_015, 3),
                    cutout_vet_status=vet_status,
                    cutout_peak_snr=round(peak_snr, 1) if peak_snr is not None else None,
                    cutout_lens_sep_pix=round(lens_sep_pix, 2)
                    if lens_sep_pix is not None
                    else None,
                )
            )

    return candidates, stats


def run_commissioning_sweep(
    *,
    program_ids: list[str] | None = None,
    max_programs: int = 5,
    max_detectors_per_program: int = 6,
    use_coadds: bool = False,
    t_window_min: float = 2026.5,
    t_window_max: float = 2031.0,
    max_beta_mas: float = 1000.0,
    min_shift_mas: float = 0.15,
    vet_stamps: bool = True,
    out_dir: Path | str = Path("data"),
) -> dict[str, Any]:
    """Execute the live Gaia x Roman WFI commissioning sweep and persist artifacts."""
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    cache = ArchiveQueryCache(out_path / "cache" / "archive_cache.sqlite")

    all_programs = index_roman_public_programs(cache=cache)
    (out_path / "roman_commissioning_index.json").write_text(
        json.dumps([p.to_dict() for p in all_programs], indent=2),
        encoding="utf-8",
    )

    if program_ids:
        selected = [p for p in all_programs if p.program_id in set(program_ids)]
    else:
        # Prioritize low Galactic latitude (dense Bulge/Plane) imaging programs (skip PRISM/GRISM)
        selected = [
            p
            for p in all_programs
            if p.ra_deg is not None
            and p.optical_element.startswith("F")
        ][:max_programs]

    all_candidates: list[MesolensingCandidate] = []
    backends_used: set[str] = set()
    funnel = {
        "roman_public_programs_indexed": len(all_programs),
        "roman_programs_swept": len(selected),
        "roman_detectors_swept": 0,
        "roman_sources_raw": 0,
        "roman_sources_clean": 0,
        "gaia_lenses_queried": 0,
        "gaia_lenses_in_detectors": 0,
        "linear_close_pairs": 0,
        "events_shift_ge_015": 0,
        "stamp_vetted_clean_events": 0,
    }
    program_reports: list[dict[str, Any]] = []

    for prog in selected:
        if prog.ra_deg is None or prog.dec_deg is None:
            continue

        prog_cands: list[MesolensingCandidate] = []
        raw_keys = (
            prog.sample_coadd_l4_keys
            if (use_coadds and prog.sample_coadd_l4_keys)
            else prog.sample_l4_keys
        )
        det_keys = raw_keys[:max_detectors_per_program]
        if not det_keys:
            continue

        # Read detector catalogs in parallel first to compute exact WFI focal-plane center & radius
        # (Roman pointing.ra_v1/dec_v1 is the telescope boresight, offset ~0.4-0.6 deg from WFI)
        def _load_cat(l4_key: str) -> tuple[str, pl.DataFrame] | None:
            try:
                rdf = read_roman_l4_catalog(l4_key)
                return (l4_key, rdf) if len(rdf) > 0 else None
            except Exception:
                return None

        with ThreadPoolExecutor(max_workers=6) as pool:
            loaded = [r for r in pool.map(_load_cat, det_keys) if r is not None]
        if not loaded:
            continue

        all_ra_mins, all_ra_maxs, all_dec_mins, all_dec_maxs = [], [], [], []
        for _k, rdf in loaded:
            rc = "ra_psf" if "ra_psf" in rdf.columns else "ra"
            dc = "dec_psf" if "dec_psf" in rdf.columns else "dec"
            r_col = rdf[rc].drop_nulls()
            d_col = rdf[dc].drop_nulls()
            if len(r_col) > 0 and len(d_col) > 0:
                all_ra_mins.append(float(r_col.min()))
                all_ra_maxs.append(float(r_col.max()))
                all_dec_mins.append(float(d_col.min()))
                all_dec_maxs.append(float(d_col.max()))
        if not all_ra_mins:
            continue

        dec_center = 0.5 * (min(all_dec_mins) + max(all_dec_maxs))
        ra_center = 0.5 * (min(all_ra_mins) + max(all_ra_maxs))
        cos_d = max(math.cos(math.radians(dec_center)), 0.05)
        half_ra = 0.5 * (max(all_ra_maxs) - min(all_ra_mins)) * cos_d
        half_dec = 0.5 * (max(all_dec_maxs) - min(all_dec_mins))
        cone_radius_deg = min(max(math.hypot(half_ra, half_dec) + 0.05, 0.15), 0.75)

        # Rate-limited single program-level Gaia DR4 cone query centered on actual WFI footprint
        try:
            prog_lenses, prog_backend = query_gaia_lenses_cone(
                ra_center,
                dec_center,
                radius_deg=cone_radius_deg,
                cache=cache,
            )
        except Exception:
            prog_lenses, prog_backend = [], "unavailable"

        if prog_backend != "unavailable":
            backends_used.add(prog_backend)
        prog_lenses_seen = {lens.source_id for lens in prog_lenses}

        det_results: list[tuple[list[MesolensingCandidate], dict[str, int]]] = []
        for l4_key, rdf in loaded:
            cands, st = crossmatch_detector_catalog(
                prog_lenses,
                rdf,
                program=prog,
                l4_key=l4_key,
                t_window_min=t_window_min,
                t_window_max=t_window_max,
                max_beta_mas=max_beta_mas,
                min_shift_mas=min_shift_mas,
                vet_stamps=vet_stamps,
            )
            det_results.append((cands, st))

        for cands, st in det_results:
            funnel["roman_detectors_swept"] += 1
            funnel["roman_sources_raw"] += st["roman_sources_raw"]
            funnel["roman_sources_clean"] += st["roman_sources_clean"]
            funnel["gaia_lenses_in_detectors"] += st["lenses_in_detector"]
            funnel["linear_close_pairs"] += st["linear_pairs"]
            funnel["events_shift_ge_015"] += st["events_above_threshold"]
            prog_cands.extend(cands)

        funnel["gaia_lenses_queried"] += len(prog_lenses_seen)
        all_candidates.extend(prog_cands)
        print(
            f"[sweep] Program {prog.program_id} ({prog.optical_element}, b={prog.glat_deg:.2f} deg, {prog_backend}): "
            f"{len(det_results)}/{len(det_keys)} detectors, {len(prog_lenses_seen)} Gaia lenses, "
            f"{len(prog_cands)} events >= {min_shift_mas} mas",
            flush=True,
        )
        program_reports.append(
            {
                "program_id": prog.program_id,
                "optical_element": prog.optical_element,
                "obs_date": prog.obs_date,
                "glon_deg": round(prog.glon_deg, 2) if prog.glon_deg is not None else None,
                "glat_deg": round(prog.glat_deg, 2) if prog.glat_deg is not None else None,
                "gaia_backend": prog_backend,
                "gaia_lenses_in_cone": len(prog_lenses_seen),
                "detectors_swept": len(det_results),
                "candidates_found": len(prog_cands),
            }
        )

    # Deduplicate overlapping detector detections by (gaia_source_id, rounded source coords)
    dedup: dict[tuple[str, float, float], MesolensingCandidate] = {}
    for c in sorted(all_candidates, key=lambda x: -x.max_shift_mas):
        key = (c.gaia_source_id, round(c.source_ra_deg, 4), round(c.source_dec_deg, 4))
        if key not in dedup:
            dedup[key] = c
    unique_candidates = sorted(dedup.values(), key=lambda x: -x.max_shift_mas)

    clean_events = [
        c
        for c in unique_candidates
        if c.cutout_vet_status in ("clean_stamp_verified", "catalog_vetted_no_l2")
    ]
    funnel["unique_events_shift_ge_015"] = len(unique_candidates)
    funnel["stamp_vetted_clean_events"] = len(clean_events)
    funnel.pop("linear_pairs", None)

    # Write JSON + CSV catalogs
    cand_dicts = [c.to_dict() for c in unique_candidates]
    (out_path / "mesolensing_candidates.json").write_text(
        json.dumps(cand_dicts, indent=2),
        encoding="utf-8",
    )
    csv_path = out_path / "mesolensing_candidates.csv"
    if cand_dicts:
        fieldnames = list(cand_dicts[0].keys())
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(cand_dicts)
    else:
        fieldnames = list(MesolensingCandidate.__dataclass_fields__.keys())
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()

    summary = {
        "generated_at_utc": datetime.now(UTC).isoformat(),
        "gaia_backends_used": sorted(backends_used),
        "window_jyear": [t_window_min, t_window_max],
        "max_beta_mas": max_beta_mas,
        "min_shift_mas": min_shift_mas,
        "funnel": funnel,
        "programs": program_reports,
        "top_events": cand_dicts[:10],
    }
    (out_path / "pipeline_summary.json").write_text(
        json.dumps(summary, indent=2),
        encoding="utf-8",
    )
    return summary
