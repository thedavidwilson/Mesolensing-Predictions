"""Lightweight Roman WFI public S3 program indexer and L4 Parquet reader.

Uses anonymous HTTPS S3 listings (`https://stpubdata.s3.amazonaws.com/`) and
~51 KB `_wcs.asdf` header downloads to map Roman public commissioning programs
before streaming only the required columns from `L4/*_cat.parquet` catalogs.
"""

from __future__ import annotations

import io
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, field
from typing import Any

import asdf
import astropy.units as u
import httpx
import polars as pl
import s3fs
from astropy.coordinates import SkyCoord

from mesolensing_predictions.archive_cache import ArchiveQueryCache

S3_HTTP_BASE = "https://stpubdata.s3.amazonaws.com"
S3_NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}

ROMAN_L4_COLUMNS = [
    "label",
    "ra",
    "dec",
    "ra_psf",
    "dec_psf",
    "ra_psf_err",
    "dec_psf_err",
    "x_psf",
    "y_psf",
    "fwhm",
    "ellipticity",
    "sharpness",
    "roundness1",
    "is_extended",
    "det_significance",
    "psf_flux",
    "psf_flux_err",
    "kron_abmag",
    "kron_abmag_err",
    "warning_flags",
    "image_flags",
    "psf_flags",
    "psf_gof",
    "nn_distance",
]


@dataclass(frozen=True)
class RomanProgramInfo:
    """Summary metadata for a public Roman commissioning program with L4 catalogs."""

    program_id: str
    n_l4_catalogs: int
    ra_deg: float | None
    dec_deg: float | None
    glon_deg: float | None
    glat_deg: float | None
    optical_element: str
    obs_date: str
    sample_wcs_key: str
    sample_l4_keys: list[str]
    sample_coadd_l4_keys: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def list_s3_prefixes(prefix: str = "roman/public/", *, timeout: float = 20.0) -> list[str]:
    """List immediate child prefixes under an S3 prefix via anonymous HTTPS."""
    prefixes: list[str] = []
    token: str | None = None
    while True:
        params: dict[str, str] = {
            "list-type": "2",
            "prefix": prefix,
            "delimiter": "/",
            "max-keys": "1000",
        }
        if token:
            params["continuation-token"] = token
        resp = httpx.get(f"{S3_HTTP_BASE}/", params=params, timeout=timeout)
        resp.raise_for_status()
        root = ET.fromstring(resp.text)
        for cp in root.findall("s3:CommonPrefixes/s3:Prefix", S3_NS):
            if cp.text:
                prefixes.append(cp.text)
        if root.findtext("s3:IsTruncated", default="false", namespaces=S3_NS) == "true":
            token = root.findtext("s3:NextContinuationToken", namespaces=S3_NS)
        else:
            break
    return prefixes


def list_s3_keys(
    prefix: str,
    *,
    suffix: str = "",
    max_keys: int = 500,
    timeout: float = 20.0,
) -> list[str]:
    """List object keys under an S3 prefix (optionally filtered by suffix)."""
    resp = httpx.get(
        f"{S3_HTTP_BASE}/",
        params={"list-type": "2", "prefix": prefix, "max-keys": str(max_keys)},
        timeout=timeout,
    )
    resp.raise_for_status()
    root = ET.fromstring(resp.text)
    keys = [
        k.text
        for k in root.findall("s3:Contents/s3:Key", S3_NS)
        if k.text and (not suffix or k.text.endswith(suffix))
    ]
    return keys


def inspect_roman_program(program_id: str, *, timeout: float = 20.0) -> RomanProgramInfo | None:
    """Inspect a single Roman public program's L4 catalogs and one L2 `_wcs.asdf` header."""
    l4_keys = list_s3_keys(
        f"roman/public/{program_id}/L4/",
        suffix="_cat.parquet",
        max_keys=500,
        timeout=timeout,
    )
    if not l4_keys:
        return None

    wcs_keys = list_s3_keys(
        f"roman/public/{program_id}/L2/",
        suffix="_wcs.asdf",
        max_keys=60,
        timeout=timeout,
    )
    ra_deg: float | None = None
    dec_deg: float | None = None
    glon_deg: float | None = None
    glat_deg: float | None = None
    optical_element = ""
    obs_date = ""
    sample_wcs = wcs_keys[0] if wcs_keys else ""

    if sample_wcs:
        rw = httpx.get(f"{S3_HTTP_BASE}/{sample_wcs}", timeout=timeout)
        rw.raise_for_status()
        with asdf.open(io.BytesIO(rw.content)) as af:
            meta = af["roman"]["meta"]
            pt = meta.get("pointing", {})
            ra_val = pt.get("ra_v1")
            dec_val = pt.get("dec_v1")
            if ra_val is not None and dec_val is not None:
                ra_deg = float(ra_val)
                dec_deg = float(dec_val)
                gal = SkyCoord(ra_deg * u.deg, dec_deg * u.deg, frame="icrs").galactic
                glon_deg = float(gal.l.deg)
                glat_deg = float(gal.b.deg)
            optical_element = str(meta.get("instrument", {}).get("optical_element", ""))
            obs_date = str(meta.get("exposure", {}).get("start_time", ""))[:10]

    # Pick up to 18 unique WFI detectors from the first exposure for clean mosaic coverage
    by_detector: dict[str, str] = {}
    for key in l4_keys:
        parts = key.split("_")
        det = next((p for p in parts if p.startswith("wfi")), None)
        if det is not None and det not in by_detector:
            by_detector[det] = key
    sample_l4 = [by_detector[d] for d in sorted(by_detector)]

    # Also list stacked L4 skycell coadd catalogs (`r0{prog}_p_*_cat.parquet`)
    coadd_keys = list_s3_keys(
        f"roman/public/{program_id}/L4/r0{program_id}_",
        suffix="_cat.parquet",
        max_keys=100,
        timeout=timeout,
    )

    return RomanProgramInfo(
        program_id=program_id,
        n_l4_catalogs=len(l4_keys),
        ra_deg=ra_deg,
        dec_deg=dec_deg,
        glon_deg=glon_deg,
        glat_deg=glat_deg,
        optical_element=optical_element,
        obs_date=obs_date,
        sample_wcs_key=sample_wcs,
        sample_l4_keys=sample_l4,
        sample_coadd_l4_keys=coadd_keys,
    )


def index_roman_public_programs(
    *,
    cache: ArchiveQueryCache | None = None,
    max_workers: int = 12,
    force_refresh: bool = False,
) -> list[RomanProgramInfo]:
    """Index all public Roman commissioning programs with L4 catalogs on S3."""

    def _fetch() -> list[dict[str, Any]]:
        prefixes = list_s3_prefixes("roman/public/")
        prog_ids = [p.strip("/").split("/")[-1] for p in prefixes]
        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            results = [r for r in pool.map(inspect_roman_program, prog_ids) if r is not None]
        results.sort(key=lambda r: abs(r.glat_deg) if r.glat_deg is not None else 999.0)
        return [r.to_dict() for r in results]

    if cache is not None:
        raw = cache.get_or_fetch(
            "roman_s3_public_index",
            {"prefix": "roman/public/"},
            _fetch,
            force_refresh=force_refresh,
        )
    else:
        raw = _fetch()

    return [RomanProgramInfo(**item) for item in raw]


def read_roman_l4_catalog(
    s3_key: str,
    *,
    columns: list[str] | None = None,
) -> pl.DataFrame:
    """Read selected columns of a Roman L4 Parquet catalog anonymously from S3."""
    fs = s3fs.S3FileSystem(anon=True)
    path = s3_key if s3_key.startswith("stpubdata/") else f"stpubdata/{s3_key}"
    wanted = columns or ROMAN_L4_COLUMNS
    with fs.open(path, "rb") as fh:
        schema_cols = set(pl.read_parquet_schema(fh).keys())
        fh.seek(0)
        present = [c for c in wanted if c in schema_cols]
        return pl.read_parquet(fh, columns=present)


def matching_l2_cal_key(l4_cat_key: str) -> str:
    """Map a Roman `L4/*_cat.parquet` S3 key to its corresponding `L2/*_cal.asdf` or `L3/*_coadd.asdf` key."""
    if "_p_" in l4_cat_key:
        return l4_cat_key.replace("/L4/", "/L3/").replace("_cat.parquet", "_coadd.asdf")
    return l4_cat_key.replace("/L4/", "/L2/").replace("_cat.parquet", "_cal.asdf")
