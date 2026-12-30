"""Analytical and numerical astrometric-microlensing ("mesolensing") kernel.

Provides:
- Einstein angular radius and unblended / luminous-lens centroid shift formulas
- Empirical lens mass estimation from Gaia absolute G magnitude and BP-RP color
- Fast linear closest-approach trajectory pre-filter
- Exact Sun-Earth L2 barycentric parallax trajectory solver (via astropy ephemerides)
- Full 5-parameter Gaia astrometric covariance + source/mass Monte Carlo propagation
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.optimize import minimize_scalar

# Relativistic constant kappa = 4*G / (c^2 * AU) in milliarcseconds per solar mass
KAPPA_MAS_PER_MSUN = 8.143927

# Sun-Earth L2 heliocentric distance factor relative to Earth (~1.01 AU)
L2_SCALE_FACTOR = 1.01007

# Roman WFI native pixel scale (mas/pix) and 2-pixel clean resolution threshold
ROMAN_WFI_PIXEL_SCALE_MAS = 110.0
ROMAN_WFI_RESOLVED_SEP_MAS = 220.0


@dataclass(frozen=True)
class MesolensingPrediction:
    """Predicted closest-approach and astrometric deflection metrics for a lens-source pair."""

    t0_jyear: float
    beta_min_mas: float
    theta_e_mas: float
    u_min: float
    max_shift_mas: float


@dataclass(frozen=True)
class ParallaxEncounterPrediction:
    """Full Sun-Earth L2 parallactic closest-approach and resolved-regime prediction."""

    t0_jyear: float
    beta_min_mas: float
    theta_e_mas: float
    u_min: float
    max_shift_mas: float
    resolved_shift_mas: float
    max_blended_shift_mas: float
    peak_magnification: float
    linear_t0_jyear: float
    linear_beta_min_mas: float


@dataclass(frozen=True)
class CovariancePosterior:
    """Monte Carlo posterior summary from 5-parameter Gaia + source + mass covariance."""

    t0_median_jyear: float
    t0_err_yr: float
    beta_min_median_mas: float
    beta_min_err_mas: float
    theta_e_median_mas: float
    theta_e_err_mas: float
    max_shift_median_mas: float
    max_shift_err_mas: float
    prob_shift_ge_015: float
    n_samples: int


@dataclass(frozen=True)
class LensMassEstimate:
    """Empirical lens mass estimate and evolutionary classification from Gaia photometry."""

    mass_msun: float
    mass_err_msun: float
    lens_class: str  # "WD", "MS", "BD", "Giant", or "Fallback"
    abs_g_mag: float


def einstein_radius_mas(
    mass_msun: float,
    parallax_lens_mas: float,
    parallax_source_mas: float = 0.0,
) -> float:
    """Compute angular Einstein radius theta_E in milliarcseconds.

    Formula: theta_E [mas] = sqrt(kappa * (M / M_sun) * pi_rel [mas]),
    where kappa = 4*G*M_sun / (c^2 * AU) * (1 rad / mas) = 8.143927 mas / M_sun.
    At 1 M_sun and pi_rel = 1 mas (1 kpc), theta_E = 2.8538 mas;
    at 1 M_sun and pi_rel = 100 mas (10 pc), theta_E = 28.538 mas.

    Returns NaN if mass <= 0 or the source is not behind the lens (pi_rel <= 0).
    """
    pi_rel_mas = parallax_lens_mas - parallax_source_mas
    if not (
        math.isfinite(mass_msun)
        and math.isfinite(pi_rel_mas)
        and mass_msun > 0.0
        and pi_rel_mas > 0.0
    ):
        return float("nan")
    return math.sqrt(KAPPA_MAS_PER_MSUN * mass_msun * pi_rel_mas)


def unblended_centroid_shift_mas(beta_mas: float, theta_e_mas: float) -> float:
    """Compute unblended background-source astrometric deflection delta_theta(u) in mas.

    Formula: delta_theta = [u / (u^2 + 2)] * theta_E, where u = beta / theta_E.
    Peaks at u = sqrt(2) with theta_E / sqrt(8).
    """
    if not (
        math.isfinite(beta_mas)
        and math.isfinite(theta_e_mas)
        and beta_mas >= 0.0
        and theta_e_mas > 0.0
    ):
        return float("nan")
    u = beta_mas / theta_e_mas
    return (u / (u * u + 2.0)) * theta_e_mas


def point_lens_magnification(u: float) -> float:
    """Compute total point-source point-lens photometric magnification A(u)."""
    if not (math.isfinite(u) and u > 0.0):
        return float("nan")
    return (u * u + 2.0) / (u * math.sqrt(u * u + 4.0))


def luminous_lens_centroid_shift_mas(
    beta_mas: float,
    theta_e_mas: float,
    flux_ratio_lens_to_source: float = 0.0,
) -> float:
    """Compute blended lens+source center-of-light astrometric shift (Dominik & Sahu 2000).

    Parameters
    ----------
    beta_mas : float
        Unperturbed angular lens-source separation in mas.
    theta_e_mas : float
        Angular Einstein radius in mas.
    flux_ratio_lens_to_source : float
        Flux ratio g = F_lens / F_source >= 0 in the observing passband.
        When g = 0 (dark or resolved lens), reduces identically to
        `unblended_centroid_shift_mas`.
    """
    if not (
        math.isfinite(beta_mas)
        and math.isfinite(theta_e_mas)
        and math.isfinite(flux_ratio_lens_to_source)
        and beta_mas >= 0.0
        and theta_e_mas > 0.0
        and flux_ratio_lens_to_source >= 0.0
    ):
        return float("nan")
    if flux_ratio_lens_to_source == 0.0:
        return unblended_centroid_shift_mas(beta_mas, theta_e_mas)
    u = beta_mas / theta_e_mas
    g = flux_ratio_lens_to_source
    root = math.sqrt(u * u + 4.0)
    num = theta_e_mas * u * (1.0 + g * (u * u + 3.0 - u * root))
    den = (1.0 + g) * (u * u + 2.0 + g * u * root)
    return num / den


def estimate_lens_mass_msun(
    phot_g_mean_mag: float | None,
    parallax_mas: float,
    bp_rp: float | None = None,
) -> LensMassEstimate:
    """Estimate foreground lens mass (M_sun) from Gaia M_G and BP-RP color.

    Uses the Gaia white-dwarf cooling sequence cut (Gentile Fusillo et al. 2021)
    and a piecewise-linear empirical M_G -> M/M_sun main-sequence relation
    calibrated to Pecaut & Mamajek (2013) and Mann et al. (2019).
    """
    if (
        phot_g_mean_mag is None
        or not math.isfinite(phot_g_mean_mag)
        or not math.isfinite(parallax_mas)
        or parallax_mas <= 0.0
    ):
        return LensMassEstimate(
            mass_msun=0.50,
            mass_err_msun=0.20,
            lens_class="Fallback",
            abs_g_mag=float("nan"),
        )

    abs_g = phot_g_mean_mag + 5.0 * math.log10(parallax_mas / 100.0)

    # White-dwarf sequence check in Gaia CMD (Gentile Fusillo et al. 2021; BP-RP < 2.0)
    if bp_rp is not None and math.isfinite(bp_rp):
        if bp_rp < 2.0 and abs_g > 9.5 and abs_g > (5.0 + 2.5 * bp_rp):
            return LensMassEstimate(
                mass_msun=0.62,
                mass_err_msun=0.12,
                lens_class="WD",
                abs_g_mag=abs_g,
            )
        # Red giant branch / subgiant check
        if abs_g < 3.0 and bp_rp > 1.0:
            return LensMassEstimate(
                mass_msun=1.20,
                mass_err_msun=0.35,
                lens_class="Giant",
                abs_g_mag=abs_g,
            )

    # Ultracool / brown dwarf regime
    if abs_g >= 16.0:
        return LensMassEstimate(
            mass_msun=0.08,
            mass_err_msun=0.03,
            lens_class="BD",
            abs_g_mag=abs_g,
        )

    # Piecewise empirical Main-Sequence M_G -> Mass (M_sun)
    mg_grid = np.array(
        [-1.0, 0.5, 2.0, 3.5, 4.7, 5.8, 7.0, 8.5, 10.0, 11.5, 13.0, 14.5, 16.0],
        dtype=float,
    )
    mass_grid = np.array(
        [3.00, 2.10, 1.55, 1.22, 1.00, 0.85, 0.72, 0.57, 0.42, 0.27, 0.17, 0.11, 0.08],
        dtype=float,
    )
    mass = float(np.interp(abs_g, mg_grid, mass_grid))
    # 12% empirical scatter for MS stars (larger for very bright or very faint ends)
    frac_err = 0.12 if 3.0 <= abs_g <= 14.0 else 0.20
    return LensMassEstimate(
        mass_msun=mass,
        mass_err_msun=mass * frac_err,
        lens_class="MS",
        abs_g_mag=abs_g,
    )


def predict_linear_encounter(
    *,
    t_ref_jyear: float,
    dra_mas: float,
    ddec_mas: float,
    pm_ra_rel_mas_yr: float,
    pm_dec_rel_mas_yr: float,
    mass_msun: float,
    parallax_lens_mas: float,
    parallax_source_mas: float = 0.0,
) -> MesolensingPrediction:
    """Predict closest-approach epoch t0, impact parameter beta_min, and peak shift.

    `dra_mas`, `ddec_mas` are (source - lens) angular offsets `(Delta alpha*, Delta delta)`
    at `t_ref_jyear`, and `pm_*_rel_mas_yr` are (source - lens) proper motions.
    """
    pm2 = pm_ra_rel_mas_yr**2 + pm_dec_rel_mas_yr**2
    theta_e = einstein_radius_mas(mass_msun, parallax_lens_mas, parallax_source_mas)
    if not (math.isfinite(pm2) and pm2 > 0.0):
        return MesolensingPrediction(
            t0_jyear=float("nan"),
            beta_min_mas=float("nan"),
            theta_e_mas=theta_e,
            u_min=float("nan"),
            max_shift_mas=float("nan"),
        )

    dt = -(dra_mas * pm_ra_rel_mas_yr + ddec_mas * pm_dec_rel_mas_yr) / pm2
    t0 = t_ref_jyear + dt
    bx = dra_mas + dt * pm_ra_rel_mas_yr
    by = ddec_mas + dt * pm_dec_rel_mas_yr
    beta_min = math.hypot(bx, by)

    if not math.isfinite(theta_e) or theta_e <= 0.0:
        return MesolensingPrediction(
            t0_jyear=t0,
            beta_min_mas=beta_min,
            theta_e_mas=float("nan"),
            u_min=float("nan"),
            max_shift_mas=float("nan"),
        )

    u_min = beta_min / theta_e
    max_shift = (
        theta_e / math.sqrt(8.0)
        if u_min <= math.sqrt(2.0)
        else unblended_centroid_shift_mas(beta_min, theta_e)
    )
    return MesolensingPrediction(
        t0_jyear=t0,
        beta_min_mas=beta_min,
        theta_e_mas=theta_e,
        u_min=u_min,
        max_shift_mas=max_shift,
    )


def _observer_xyz_au(
    jyears: np.ndarray,
    *,
    observer: str = "L2",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return heliocentric/barycentric ICRS observer XYZ in AU for given Julian years."""
    times = Time(jyears, format="jyear")
    earth = get_body_barycentric("earth", times)
    scale = L2_SCALE_FACTOR if observer.upper() == "L2" else 1.0
    return (
        np.asarray(earth.x.to_value("au"), dtype=float) * scale,
        np.asarray(earth.y.to_value("au"), dtype=float) * scale,
        np.asarray(earth.z.to_value("au"), dtype=float) * scale,
    )


def parallactic_offsets_mas(
    ra_deg: float,
    dec_deg: float,
    parallax_rel_mas: float,
    jyears: np.ndarray,
    *,
    observer: str = "L2",
) -> tuple[np.ndarray, np.ndarray]:
    """Compute annual parallactic displacement (Delta alpha*, Delta delta) in mas.

    Returns the shift of the foreground lens relative to the background source
    (i.e. +pi_rel parallax factor on the lens position). Subtract from
    (source - lens) to get the apparent (source - lens) separation.
    """
    ra_rad = math.radians(ra_deg)
    dec_rad = math.radians(dec_deg)
    x_au, y_au, z_au = _observer_xyz_au(jyears, observer=observer)
    dra_par = parallax_rel_mas * (x_au * math.sin(ra_rad) - y_au * math.cos(ra_rad))
    ddec_par = parallax_rel_mas * (
        x_au * math.cos(ra_rad) * math.sin(dec_rad)
        + y_au * math.sin(ra_rad) * math.sin(dec_rad)
        - z_au * math.cos(dec_rad)
    )
    return dra_par, ddec_par


def predict_parallax_encounter(
    *,
    ra_deg: float,
    dec_deg: float,
    t_ref_jyear: float,
    dra_mas: float,
    ddec_mas: float,
    pm_ra_rel_mas_yr: float,
    pm_dec_rel_mas_yr: float,
    mass_msun: float,
    parallax_lens_mas: float,
    parallax_source_mas: float = 0.0,
    flux_ratio_lens_to_source: float = 0.0,
    observer: str = "L2",
    t_min_jyear: float | None = None,
    t_max_jyear: float | None = None,
    resolved_sep_mas: float = ROMAN_WFI_RESOLVED_SEP_MAS,
) -> ParallaxEncounterPrediction:
    """Solve closest approach including exact Earth/L2 annual parallactic motion.

    Parameters
    ----------
    ra_deg, dec_deg : float
        ICRS sky coordinates of the encounter in degrees.
    t_ref_jyear : float
        Reference epoch for `(dra_mas, ddec_mas)` (e.g., Gaia DR3 2016.0 or DR4 2017.5).
    dra_mas, ddec_mas : float
        Unperturbed `(source - lens)` angular offsets `(Delta alpha*, Delta delta)` in mas
        at `t_ref_jyear` (barycentric).
    pm_ra_rel_mas_yr, pm_dec_rel_mas_yr : float
        Relative `(source - lens)` proper motions in mas/yr.
    """
    lin = predict_linear_encounter(
        t_ref_jyear=t_ref_jyear,
        dra_mas=dra_mas,
        ddec_mas=ddec_mas,
        pm_ra_rel_mas_yr=pm_ra_rel_mas_yr,
        pm_dec_rel_mas_yr=pm_dec_rel_mas_yr,
        mass_msun=mass_msun,
        parallax_lens_mas=parallax_lens_mas,
        parallax_source_mas=parallax_source_mas,
    )
    if not (math.isfinite(lin.t0_jyear) and math.isfinite(lin.theta_e_mas)):
        return ParallaxEncounterPrediction(
            t0_jyear=float("nan"),
            beta_min_mas=float("nan"),
            theta_e_mas=lin.theta_e_mas,
            u_min=float("nan"),
            max_shift_mas=float("nan"),
            resolved_shift_mas=float("nan"),
            max_blended_shift_mas=float("nan"),
            peak_magnification=float("nan"),
            linear_t0_jyear=lin.t0_jyear,
            linear_beta_min_mas=lin.beta_min_mas,
        )

    pi_rel = parallax_lens_mas - parallax_source_mas
    lo = t_min_jyear if t_min_jyear is not None else lin.t0_jyear - 1.5
    hi = t_max_jyear if t_max_jyear is not None else lin.t0_jyear + 1.5
    if hi <= lo:
        lo, hi = lin.t0_jyear - 1.5, lin.t0_jyear + 1.5

    # Coarse 1-day grid search to handle multi-minima parallactic loops
    n_grid = max(200, int((hi - lo) * 365.25) + 1)
    t_grid = np.linspace(lo, hi, n_grid)
    par_ra, par_dec = parallactic_offsets_mas(
        ra_deg, dec_deg, pi_rel, t_grid, observer=observer
    )
    dt = t_grid - t_ref_jyear
    # Apparent (source - lens) = barycentric (source - lens) - lens_parallax
    sep_ra = dra_mas + dt * pm_ra_rel_mas_yr - par_ra
    sep_dec = ddec_mas + dt * pm_dec_rel_mas_yr - par_dec
    sep_grid = np.hypot(sep_ra, sep_dec)

    idx_min = int(np.argmin(sep_grid))
    bracket_lo = float(t_grid[max(0, idx_min - 2)])
    bracket_hi = float(t_grid[min(n_grid - 1, idx_min + 2)])

    def _sep_at(t_val: float) -> float:
        p_ra, p_dec = parallactic_offsets_mas(
            ra_deg, dec_deg, pi_rel, np.array([t_val]), observer=observer
        )
        d = t_val - t_ref_jyear
        return float(
            math.hypot(
                dra_mas + d * pm_ra_rel_mas_yr - float(p_ra[0]),
                ddec_mas + d * pm_dec_rel_mas_yr - float(p_dec[0]),
            )
        )

    res = minimize_scalar(_sep_at, bounds=(bracket_lo, bracket_hi), method="bounded")
    t0_exact = float(res.x)
    beta_min_exact = float(res.fun)
    theta_e = lin.theta_e_mas
    u_min = beta_min_exact / theta_e

    # Unblended peak shift along the trajectory
    max_shift = (
        theta_e / math.sqrt(8.0)
        if u_min <= math.sqrt(2.0)
        else unblended_centroid_shift_mas(beta_min_exact, theta_e)
    )

    # Resolved-regime peak shift (when beta >= resolved_sep_mas, e.g. 2 WFI pixels)
    resolved_beta = max(beta_min_exact, resolved_sep_mas)
    resolved_shift = unblended_centroid_shift_mas(resolved_beta, theta_e)

    # Luminous-lens blended peak shift across the sampled trajectory
    u_grid = sep_grid / theta_e
    if flux_ratio_lens_to_source > 0.0:
        blended_shifts = [
            luminous_lens_centroid_shift_mas(float(b), theta_e, flux_ratio_lens_to_source)
            for b in sep_grid
        ]
        max_blended = float(np.nanmax(blended_shifts))
    else:
        max_blended = max_shift

    peak_mag = point_lens_magnification(max(u_min, 1e-6))
    _ = u_grid

    return ParallaxEncounterPrediction(
        t0_jyear=t0_exact,
        beta_min_mas=beta_min_exact,
        theta_e_mas=theta_e,
        u_min=u_min,
        max_shift_mas=max_shift,
        resolved_shift_mas=resolved_shift,
        max_blended_shift_mas=max_blended,
        peak_magnification=peak_mag,
        linear_t0_jyear=lin.t0_jyear,
        linear_beta_min_mas=lin.beta_min_mas,
    )


def build_gaia_covariance_matrix(
    *,
    ra_error_mas: float,
    dec_error_mas: float,
    parallax_error_mas: float,
    pmra_error_mas_yr: float,
    pmdec_error_mas_yr: float,
    ra_dec_corr: float = 0.0,
    ra_parallax_corr: float = 0.0,
    ra_pmra_corr: float = 0.0,
    ra_pmdec_corr: float = 0.0,
    dec_parallax_corr: float = 0.0,
    dec_pmra_corr: float = 0.0,
    dec_pmdec_corr: float = 0.0,
    parallax_pmra_corr: float = 0.0,
    parallax_pmdec_corr: float = 0.0,
    pmra_pmdec_corr: float = 0.0,
) -> np.ndarray:
    """Build the 5x5 Gaia astrometric covariance matrix in order (ra*, dec, plx, pmra, pmdec)."""
    sig = np.array(
        [
            max(float(ra_error_mas), 1e-6),
            max(float(dec_error_mas), 1e-6),
            max(float(parallax_error_mas), 1e-6),
            max(float(pmra_error_mas_yr), 1e-6),
            max(float(pmdec_error_mas_yr), 1e-6),
        ],
        dtype=float,
    )
    corr = np.array(
        [
            [1.0, ra_dec_corr, ra_parallax_corr, ra_pmra_corr, ra_pmdec_corr],
            [ra_dec_corr, 1.0, dec_parallax_corr, dec_pmra_corr, dec_pmdec_corr],
            [
                ra_parallax_corr,
                dec_parallax_corr,
                1.0,
                parallax_pmra_corr,
                parallax_pmdec_corr,
            ],
            [ra_pmra_corr, dec_pmra_corr, parallax_pmra_corr, 1.0, pmra_pmdec_corr],
            [ra_pmdec_corr, dec_pmdec_corr, parallax_pmdec_corr, pmra_pmdec_corr, 1.0],
        ],
        dtype=float,
    )
    corr = np.nan_to_num(corr, nan=0.0)
    corr = np.clip(corr, -0.999, 0.999)
    np.fill_diagonal(corr, 1.0)
    cov = np.outer(sig, sig) * corr
    # Ensure positive semi-definiteness after catalog rounding
    eigvals, eigvecs = np.linalg.eigh(cov)
    eigvals = np.maximum(eigvals, 1e-12)
    return (eigvecs * eigvals) @ eigvecs.T


def propagate_encounter_uncertainties(
    *,
    ra_deg: float,
    dec_deg: float,
    t_ref_jyear: float,
    dra_mas: float,
    ddec_mas: float,
    pm_ra_lens_mas_yr: float,
    pm_dec_lens_mas_yr: float,
    parallax_lens_mas: float,
    mass_msun: float,
    mass_err_msun: float,
    gaia_cov: np.ndarray,
    source_ra_err_mas: float = 5.0,
    source_dec_err_mas: float = 5.0,
    pm_ra_source_mas_yr: float = 0.0,
    pm_dec_source_mas_yr: float = 0.0,
    parallax_source_mas: float = 0.0,
    include_parallax: bool = True,
    observer: str = "L2",
    n_samples: int = 400,
    seed: int = 42,
) -> CovariancePosterior:
    """Propagate 5D Gaia lens covariance + Roman source PSF errors + mass error via Monte Carlo.

    Vectorizes the parallactic trajectory evaluation at the nominal closest-approach
    window for fast, deterministic posterior uncertainties.
    """
    rng = np.random.default_rng(seed)
    draws = rng.multivariate_normal(np.zeros(5), gaia_cov, size=n_samples)
    src_dra_err = rng.normal(0.0, max(source_ra_err_mas, 1e-6), size=n_samples)
    src_ddec_err = rng.normal(0.0, max(source_dec_err_mas, 1e-6), size=n_samples)
    mass_draws = np.clip(
        rng.normal(mass_msun, max(mass_err_msun, 1e-6), size=n_samples),
        0.02,
        None,
    )

    # Lens perturbations: draws[:, 0]=d(ra*), 1=d(dec), 2=d(plx), 3=d(pmra), 4=d(pmdec)
    # Since dra = source - lens, a positive lens perturbation subtracts from dra.
    dra_s = dra_mas - draws[:, 0] + src_dra_err
    ddec_s = ddec_mas - draws[:, 1] + src_ddec_err
    plx_s = np.clip(parallax_lens_mas + draws[:, 2] - parallax_source_mas, 1e-4, None)
    pm_ra_rel_s = pm_ra_source_mas_yr - (pm_ra_lens_mas_yr + draws[:, 3])
    pm_dec_rel_s = pm_dec_source_mas_yr - (pm_dec_lens_mas_yr + draws[:, 4])

    pm2 = pm_ra_rel_s**2 + pm_dec_rel_s**2
    dt_lin = -(dra_s * pm_ra_rel_s + ddec_s * pm_dec_rel_s) / pm2
    t0_lin = t_ref_jyear + dt_lin
    bx_lin = dra_s + dt_lin * pm_ra_rel_s
    by_lin = ddec_s + dt_lin * pm_dec_rel_s
    beta_s = np.hypot(bx_lin, by_lin)
    t0_s = t0_lin.copy()

    if include_parallax:
        # Vectorized evaluation on a fine grid around median linear t0
        t_med = float(np.nanmedian(t0_lin))
        t_span = max(0.75, float(np.nanstd(t0_lin)) * 4.0)
        t_span = min(t_span, 2.5)
        t_grid = np.linspace(t_med - t_span, t_med + t_span, 365)
        # Unit parallax factors (pi_rel = 1 mas)
        unit_ra, unit_dec = parallactic_offsets_mas(
            ra_deg, dec_deg, 1.0, t_grid, observer=observer
        )
        dt_grid = t_grid[None, :] - t_ref_jyear  # (1, T)
        sep_ra = dra_s[:, None] + pm_ra_rel_s[:, None] * dt_grid - plx_s[:, None] * unit_ra[None, :]
        sep_dec = (
            ddec_s[:, None] + pm_dec_rel_s[:, None] * dt_grid - plx_s[:, None] * unit_dec[None, :]
        )
        sep_mat = np.hypot(sep_ra, sep_dec)
        min_idx = np.argmin(sep_mat, axis=1)
        t0_s = t_grid[min_idx]
        beta_s = sep_mat[np.arange(n_samples), min_idx]

    theta_e_s = np.sqrt(KAPPA_MAS_PER_MSUN * mass_draws * plx_s)
    u_s = beta_s / theta_e_s
    shift_s = np.where(
        u_s <= math.sqrt(2.0),
        theta_e_s / math.sqrt(8.0),
        (u_s / (u_s * u_s + 2.0)) * theta_e_s,
    )

    def _med_err(arr: np.ndarray) -> tuple[float, float]:
        q16, q50, q84 = np.nanpercentile(arr, [16.0, 50.0, 84.0])
        return float(q50), float(0.5 * (q84 - q16))

    t0_med, t0_err = _med_err(t0_s)
    b_med, b_err = _med_err(beta_s)
    te_med, te_err = _med_err(theta_e_s)
    sh_med, sh_err = _med_err(shift_s)
    prob_015 = float(np.mean(shift_s >= 0.15))

    return CovariancePosterior(
        t0_median_jyear=t0_med,
        t0_err_yr=t0_err,
        beta_min_median_mas=b_med,
        beta_min_err_mas=b_err,
        theta_e_median_mas=te_med,
        theta_e_err_mas=te_err,
        max_shift_median_mas=sh_med,
        max_shift_err_mas=sh_err,
        prob_shift_ge_015=prob_015,
        n_samples=n_samples,
    )
