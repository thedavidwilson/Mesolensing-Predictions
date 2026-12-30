"""Resilient Gaia DR4 / DR3 foreground lens client with local SQLite caching.

Attempts ESA Gaia DR4 TAP (`gaiadr4.gaia_source`, reference epoch J2017.5) first
and automatically falls back to the CfA VizieR Gaia DR3 mirror (`I/355/gaiadr3`,
reference epoch J2016.0) when ESA TAP is unavailable (e.g., HTTP 503/timeout).
Every returned record carries its explicit `gaia_release` and `ref_epoch_jyear`.
"""

from __future__ import annotations

import csv
import io
import math
import threading
import time
from dataclasses import asdict, dataclass
from typing import Any

import httpx

from mesolensing_predictions.archive_cache import ArchiveQueryCache

ESA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
CFA_VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

# Serialized rate-limiter for ESA Gaia TAP to avoid concurrent 503 throttling
_ESA_LOCK = threading.Lock()
_ESA_LAST_CALL = 0.0
_ESA_CONSECUTIVE_FAILURES = 0

VIZIER_DR3_COLUMNS = (
    "Source,RA_ICRS,DE_ICRS,e_RA_ICRS,e_DE_ICRS,"
    "Plx,e_Plx,pmRA,e_pmRA,pmDE,e_pmDE,"
    "RADEcor,RAPlxcor,RApmRAcor,RApmDEcor,"
    "DEPlxcor,DEpmRAcor,DEpmDEcor,"
    "PlxpmRAcor,PlxpmDEcor,pmRApmDEcor,"
    "Gmag,BP-RP,RUWE,NSS"
)


@dataclass(frozen=True)
class GaiaLens:
    """Foreground high-proper-motion lens star with 5D astrometry & covariance."""

    source_id: str
    gaia_release: str  # "DR4" or "DR3"
    ref_epoch_jyear: float  # 2017.5 for DR4, 2016.0 for DR3
    ra_deg: float
    dec_deg: float
    ra_error_mas: float
    dec_error_mas: float
    parallax_mas: float
    parallax_error_mas: float
    pmra_mas_yr: float
    pmra_error_mas_yr: float
    pmdec_mas_yr: float
    pmdec_error_mas_yr: float
    ra_dec_corr: float = 0.0
    ra_parallax_corr: float = 0.0
    ra_pmra_corr: float = 0.0
    ra_pmdec_corr: float = 0.0
    dec_parallax_corr: float = 0.0
    dec_pmra_corr: float = 0.0
    dec_pmdec_corr: float = 0.0
    parallax_pmra_corr: float = 0.0
    parallax_pmdec_corr: float = 0.0
    pmra_pmdec_corr: float = 0.0
    phot_g_mean_mag: float | None = None
    bp_rp: float | None = None
    ruwe: float | None = None
    non_single_star: int = 0

    @property
    def pm_total_mas_yr(self) -> float:
        return math.hypot(self.pmra_mas_yr, self.pmdec_mas_yr)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _safe_float(val: Any, default: float = float("nan")) -> float:
    if val is None:
        return default
    s = str(val).strip()
    if not s or s.lower() in ("nan", "null", "none", "--"):
        return default
    try:
        return float(s)
    except ValueError:
        return default


def _safe_opt_float(val: Any) -> float | None:
    v = _safe_float(val)
    return v if math.isfinite(v) else None


def _query_esa_dr4_cone(
    ra_deg: float,
    dec_deg: float,
    radius_deg: float,
    *,
    min_pm_mas_yr: float = 25.0,
    min_plx_snr: float = 5.0,
    max_ruwe: float = 1.4,
    include_nearby_wd_bd: bool = True,
    timeout: float = 30.0,
) -> list[dict[str, Any]]:
    global _ESA_LAST_CALL
    pm_clause = (
        f"(pm >= {min_pm_mas_yr:.2f} OR (pm >= 15.00 AND parallax >= 10.00))"
        if include_nearby_wd_bd
        else f"pm >= {min_pm_mas_yr:.2f}"
    )
    query = (
        "SELECT source_id, ra, dec, ra_error, dec_error, "
        "parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, "
        "ra_dec_corr, ra_parallax_corr, ra_pmra_corr, ra_pmdec_corr, "
        "dec_parallax_corr, dec_pmra_corr, dec_pmdec_corr, "
        "parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr, "
        "phot_g_mean_mag, bp_rp, ruwe "
        "FROM gaiadr4.gaia_source "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {radius_deg:.4f})) = 1 "
        f"AND {pm_clause} "
        f"AND parallax_over_error >= {min_plx_snr:.2f} "
        f"AND parallax_error < 1.0 "
        f"AND visibility_periods_used >= 10 "
        f"AND ruwe IS NOT NULL AND ruwe < {max_ruwe:.2f}"
    )
    with _ESA_LOCK:
        elapsed = time.monotonic() - _ESA_LAST_CALL
        if elapsed < 1.0:
            time.sleep(1.0 - elapsed)
        resp = httpx.get(
            ESA_TAP_URL,
            params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
            timeout=timeout,
        )
        _ESA_LAST_CALL = time.monotonic()
    resp.raise_for_status()
    reader = csv.DictReader(io.StringIO(resp.text))
    rows: list[dict[str, Any]] = []
    for r in reader:
        if not r.get("source_id"):
            continue
        nss_raw = _safe_float(r.get("non_single_star"), 0.0)
        rows.append(
            GaiaLens(
                source_id=str(r["source_id"]).strip(),
                gaia_release="DR4",
                ref_epoch_jyear=2017.5,
                ra_deg=_safe_float(r["ra"]),
                dec_deg=_safe_float(r["dec"]),
                ra_error_mas=_safe_float(r["ra_error"], 0.1),
                dec_error_mas=_safe_float(r["dec_error"], 0.1),
                parallax_mas=_safe_float(r["parallax"]),
                parallax_error_mas=_safe_float(r["parallax_error"], 0.1),
                pmra_mas_yr=_safe_float(r["pmra"]),
                pmra_error_mas_yr=_safe_float(r["pmra_error"], 0.1),
                pmdec_mas_yr=_safe_float(r["pmdec"]),
                pmdec_error_mas_yr=_safe_float(r["pmdec_error"], 0.1),
                ra_dec_corr=_safe_float(r.get("ra_dec_corr"), 0.0),
                ra_parallax_corr=_safe_float(r.get("ra_parallax_corr"), 0.0),
                ra_pmra_corr=_safe_float(r.get("ra_pmra_corr"), 0.0),
                ra_pmdec_corr=_safe_float(r.get("ra_pmdec_corr"), 0.0),
                dec_parallax_corr=_safe_float(r.get("dec_parallax_corr"), 0.0),
                dec_pmra_corr=_safe_float(r.get("dec_pmra_corr"), 0.0),
                dec_pmdec_corr=_safe_float(r.get("dec_pmdec_corr"), 0.0),
                parallax_pmra_corr=_safe_float(r.get("parallax_pmra_corr"), 0.0),
                parallax_pmdec_corr=_safe_float(r.get("parallax_pmdec_corr"), 0.0),
                pmra_pmdec_corr=_safe_float(r.get("pmra_pmdec_corr"), 0.0),
                phot_g_mean_mag=_safe_opt_float(r.get("phot_g_mean_mag")),
                bp_rp=_safe_opt_float(r.get("bp_rp")),
                ruwe=_safe_opt_float(r.get("ruwe")),
                non_single_star=int(nss_raw) if math.isfinite(nss_raw) else 0,
            ).to_dict()
        )
    return rows


def _query_vizier_dr3_cone(
    ra_deg: float,
    dec_deg: float,
    radius_deg: float,
    *,
    min_pm_mas_yr: float = 25.0,
    min_plx_snr: float = 5.0,
    max_ruwe: float = 1.4,
    include_nearby_wd_bd: bool = True,
    timeout: float = 60.0,
) -> list[dict[str, Any]]:
    radius_arcmin = radius_deg * 60.0
    pm_floor = min(min_pm_mas_yr, 15.0) if include_nearby_wd_bd else min_pm_mas_yr
    resp = httpx.get(
        CFA_VIZIER_URL,
        params={
            "-source": "I/355/gaiadr3",
            "-c": f"{ra_deg:.6f} {dec_deg:+.6f}",
            "-c.rm": f"{radius_arcmin:.2f}",
            "-out": VIZIER_DR3_COLUMNS,
            "PM": f">={pm_floor:.1f}",
            "RPlx": f">={min_plx_snr:.1f}",
            "-out.max": "50000",
        },
        timeout=timeout,
    )
    resp.raise_for_status()

    data_lines = [
        line
        for line in resp.text.splitlines()
        if line.strip() and not line.startswith("#")
    ]
    if len(data_lines) < 4:
        return []
    header = [h.strip() for h in data_lines[0].split("\t")]
    # data_lines[1] is units, data_lines[2] is dashes
    rows: list[dict[str, Any]] = []
    for line in data_lines[3:]:
        parts = line.split("\t")
        if len(parts) < len(header):
            continue
        r = dict(zip(header, parts, strict=False))
        ruwe = _safe_opt_float(r.get("RUWE"))
        nss_raw = _safe_float(r.get("NSS"), 0.0)
        nss_val = int(nss_raw) if math.isfinite(nss_raw) else 0
        if nss_val == 0 and ruwe is not None and ruwe >= max_ruwe:
            continue
        plx = _safe_float(r.get("Plx"))
        plx_err = _safe_float(r.get("e_Plx"), 99.0)
        pmra = _safe_float(r.get("pmRA"))
        pmdec = _safe_float(r.get("pmDE"))
        if not (
            math.isfinite(plx)
            and plx > 0.0
            and math.isfinite(plx_err)
            and plx_err < 1.0
            and math.isfinite(pmra)
            and math.isfinite(pmdec)
        ):
            continue
        pm_tot = math.hypot(pmra, pmdec)
        if pm_tot < min_pm_mas_yr and not (include_nearby_wd_bd and pm_tot >= 15.0 and plx >= 10.0):
            continue
        rows.append(
            GaiaLens(
                source_id=str(r["Source"]).strip(),
                gaia_release="DR3",
                ref_epoch_jyear=2016.0,
                ra_deg=_safe_float(r["RA_ICRS"]),
                dec_deg=_safe_float(r["DE_ICRS"]),
                ra_error_mas=_safe_float(r["e_RA_ICRS"], 0.1),
                dec_error_mas=_safe_float(r["e_DE_ICRS"], 0.1),
                parallax_mas=plx,
                parallax_error_mas=_safe_float(r["e_Plx"], 0.1),
                pmra_mas_yr=pmra,
                pmra_error_mas_yr=_safe_float(r["e_pmRA"], 0.1),
                pmdec_mas_yr=pmdec,
                pmdec_error_mas_yr=_safe_float(r["e_pmDE"], 0.1),
                ra_dec_corr=_safe_float(r.get("RADEcor"), 0.0),
                ra_parallax_corr=_safe_float(r.get("RAPlxcor"), 0.0),
                ra_pmra_corr=_safe_float(r.get("RApmRAcor"), 0.0),
                ra_pmdec_corr=_safe_float(r.get("RApmDEcor"), 0.0),
                dec_parallax_corr=_safe_float(r.get("DEPlxcor"), 0.0),
                dec_pmra_corr=_safe_float(r.get("DEpmRAcor"), 0.0),
                dec_pmdec_corr=_safe_float(r.get("DEpmDEcor"), 0.0),
                parallax_pmra_corr=_safe_float(r.get("PlxpmRAcor"), 0.0),
                parallax_pmdec_corr=_safe_float(r.get("PlxpmDEcor"), 0.0),
                pmra_pmdec_corr=_safe_float(r.get("pmRApmDEcor"), 0.0),
                phot_g_mean_mag=_safe_opt_float(r.get("Gmag")),
                bp_rp=_safe_opt_float(r.get("BP-RP")),
                ruwe=ruwe,
                non_single_star=nss_val,
            ).to_dict()
        )
    return rows


def query_gaia_lenses_cone(
    ra_deg: float,
    dec_deg: float,
    radius_deg: float = 0.45,
    *,
    min_pm_mas_yr: float = 25.0,
    min_plx_snr: float = 5.0,
    max_ruwe: float = 1.4,
    include_nearby_wd_bd: bool = True,
    prefer_dr4: bool = True,
    cache: ArchiveQueryCache | None = None,
    force_refresh: bool = False,
) -> tuple[list[GaiaLens], str]:
    """Query foreground Gaia lenses in a cone, returning `(lenses, backend_used)`."""
    params = {
        "ra": round(ra_deg, 4),
        "dec": round(dec_deg, 4),
        "radius_deg": round(radius_deg, 4),
        "min_pm": min_pm_mas_yr,
        "min_plx_snr": min_plx_snr,
        "max_ruwe": max_ruwe,
        "include_nearby_wd_bd": include_nearby_wd_bd,
        "prefer_dr4": prefer_dr4,
    }

    def _fetch() -> dict[str, Any]:
        global _ESA_CONSECUTIVE_FAILURES
        if prefer_dr4 and _ESA_CONSECUTIVE_FAILURES < 3:
            for attempt in range(2):
                try:
                    rows = _query_esa_dr4_cone(
                        ra_deg,
                        dec_deg,
                        radius_deg,
                        min_pm_mas_yr=min_pm_mas_yr,
                        min_plx_snr=min_plx_snr,
                        max_ruwe=max_ruwe,
                        include_nearby_wd_bd=include_nearby_wd_bd,
                    )
                    _ESA_CONSECUTIVE_FAILURES = 0
                    return {"backend": "ESA_Gaia_DR4_TAP", "rows": rows}
                except Exception:
                    if attempt == 0:
                        time.sleep(1.5)
            _ESA_CONSECUTIVE_FAILURES += 1
        rows = _query_vizier_dr3_cone(
            ra_deg,
            dec_deg,
            radius_deg,
            min_pm_mas_yr=min_pm_mas_yr,
            min_plx_snr=min_plx_snr,
            max_ruwe=max_ruwe,
            include_nearby_wd_bd=include_nearby_wd_bd,
        )
        return {"backend": "CfA_VizieR_Gaia_DR3", "rows": rows}

    if cache is not None:
        payload = cache.get_or_fetch(
            "gaia_lens_cone_dr4_clean",
            params,
            _fetch,
            force_refresh=force_refresh,
        )
    else:
        payload = _fetch()

    lenses = [GaiaLens(**row) for row in payload["rows"]]
    return lenses, str(payload["backend"])
