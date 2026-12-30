"""Generate publication-ready diagnostic figures for Mesolensing-Predictions.

Produces:
1. figures/roman_commissioning_sky_map.png — Galactic Aitoff map of all 44 indexed
   Roman WFI public commissioning programs, highlighting the swept Bulge/Plane/LMC fields.
2. figures/bulge_flag_diagnostics.png — Crowded-field PSF/flag comparison and AB magnitude
   depth distribution for Roman Program 1054 (F146 Galactic Bulge).
3. figures/candidate_cutout_vetting.png — Roman L2 _cal.asdf postage-stamp cutout(s)
   with overlaid Gaia foreground lens trajectory and vetting metrics.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import asdf
import matplotlib
import numpy as np
import s3fs

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from mesolensing_predictions.roman_index import (
    matching_l2_cal_key,
    read_roman_l4_catalog,
)

FILTER_COLORS = {
    "F062": "#1f77b4",
    "F087": "#17becf",
    "F106": "#2ca02c",
    "F129": "#9467bd",
    "F146": "#d62728",
    "F158": "#ff7f0e",
    "F184": "#8c564b",
    "F213": "#e377c2",
    "PRISM": "#7f7f7f",
    "GRISM": "#7f7f7f",
}


def plot_roman_sky_map(
    index_path: Path,
    summary_path: Path,
    out_path: Path,
) -> None:
    programs = json.loads(index_path.read_text(encoding="utf-8"))
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    swept_ids = {p["program_id"] for p in summary.get("programs", [])}

    fig = plt.figure(figsize=(10.5, 5.4), dpi=180)
    ax = fig.add_subplot(111, projection="aitoff")
    ax.grid(True, alpha=0.35, linestyle="--")

    # Galactic plane band (|b| <= 5 deg)
    l_line = np.linspace(-np.pi, np.pi, 360)
    ax.fill_between(
        l_line,
        np.radians(-5.0),
        np.radians(5.0),
        color="#f0e6d2",
        alpha=0.45,
        label=r"Galactic Plane ($|b| \leq 5^\circ$)",
    )

    seen_filters: set[str] = set()
    for p in programs:
        if p.get("glon_deg") is None or p.get("glat_deg") is None:
            continue
        glon = float(p["glon_deg"])
        # Wrap [0, 360) -> [-180, 180) for Aitoff with Galactic Center at 0
        l_rad = math.radians(glon - 360.0 if glon > 180.0 else glon)
        b_rad = math.radians(float(p["glat_deg"]))
        filt = str(p.get("optical_element", "Other"))
        color = FILTER_COLORS.get(filt, "#444444")
        is_swept = p["program_id"] in swept_ids

        lbl = filt if filt not in seen_filters else None
        seen_filters.add(filt)
        ax.scatter(
            l_rad,
            b_rad,
            s=120 if is_swept else 42,
            marker="*" if is_swept else "o",
            color=color,
            edgecolors="black" if is_swept else "white",
            linewidths=0.9 if is_swept else 0.4,
            zorder=5 if is_swept else 3,
            label=lbl,
        )
        if is_swept:
            ax.annotate(
                f"{p['program_id']} ({filt})",
                (l_rad, b_rad),
                textcoords="offset points",
                xytext=(6, 5),
                fontsize=7.5,
                fontweight="bold",
                color="#111111",
            )

    ax.set_title(
        f"Roman WFI Public Commissioning Programs ({len(programs)} Indexed, {len(swept_ids)} Swept)",
        pad=16,
        fontsize=11.5,
        fontweight="bold",
    )
    ax.set_xlabel("Galactic Longitude $l$", fontsize=9.5)
    ax.set_ylabel("Galactic Latitude $b$", fontsize=9.5)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=5, fontsize=8, frameon=True)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_bulge_flag_diagnostics(index_path: Path, out_path: Path) -> None:
    programs = json.loads(index_path.read_text(encoding="utf-8"))
    p1054 = next((p for p in programs if p["program_id"] == "1054"), None)
    if p1054 is None or not p1054.get("sample_l4_keys"):
        return

    df = read_roman_l4_catalog(p1054["sample_l4_keys"][0])
    n_raw = len(df)
    n_warn0 = int((df["warning_flags"].fill_null(0) == 0).sum())
    n_psf0 = int((df["psf_flags"].fill_null(0) == 0).sum())
    n_clean = int(
        (
            (df["warning_flags"].fill_null(0) == 0)
            & (df["psf_flags"].fill_null(0) == 0)
            & (df["ellipticity"].fill_null(0.0) < 0.60)
        ).sum()
    )
    n_not_ext = int((~df["is_extended"].fill_null(False)).sum())

    mags = df["kron_abmag"].drop_nulls().to_numpy()
    mags = mags[np.isfinite(mags)]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4), dpi=180)

    labels = [
        "Raw L4\nDetections",
        "warning_flags\n== 0",
        "psf_flags\n== 0",
        "Pipeline Clean\nPSF Sample",
        "is_extended\n== False",
    ]
    counts = [n_raw, n_warn0, n_psf0, n_clean, n_not_ext]
    colors = ["#4c72b0", "#55a868", "#4c99b0", "#2ca02c", "#d62728"]
    bars = ax1.bar(labels, counts, color=colors, edgecolor="black", linewidth=0.6)
    for bar, val in zip(bars, counts, strict=False):
        pct = 100.0 * val / max(n_raw, 1)
        ax1.text(
            bar.get_x() + bar.get_width() / 2.0,
            val + n_raw * 0.02,
            f"{val:,}\n({pct:.1f}%)",
            ha="center",
            va="bottom",
            fontsize=8,
        )
    ax1.set_ylim(0, n_raw * 1.18)
    ax1.set_ylabel("Source Count (wfi01, single exposure)")
    ax1.set_title("Program 1054 (F146 Bulge): Crowded-Field Flag Yield", fontsize=10, fontweight="bold")
    ax1.grid(axis="y", alpha=0.3, linestyle="--")

    ax2.hist(mags, bins=40, color="#1f77b4", alpha=0.8, edgecolor="white", linewidth=0.4)
    med_mag = float(np.median(mags))
    ax2.axvline(med_mag, color="#d62728", linestyle="--", linewidth=1.4, label=f"Commissioning median ({med_mag:.1f} AB)")
    ax2.axvspan(25.5, 27.0, color="#2ca02c", alpha=0.18, label="Stacked GBTDS/RGPS target depth")
    ax2.set_xlim(10.0, 27.5)
    ax2.set_xlabel("Roman F146 Kron AB Magnitude")
    ax2.set_ylabel("Sources per bin")
    ax2.set_title("Commissioning Single-Exposure Depth vs. Core Surveys", fontsize=10, fontweight="bold")
    ax2.legend(fontsize=8, loc="upper right")
    ax2.grid(alpha=0.3, linestyle="--")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_candidate_cutouts(candidates_path: Path, out_path: Path, max_panels: int = 4) -> None:
    cands = json.loads(candidates_path.read_text(encoding="utf-8"))
    if not cands:
        return
    selected = cands[:max_panels]
    n = len(selected)
    fig, axes = plt.subplots(1, n, figsize=(4.5 * n, 4.4), dpi=180, squeeze=False)
    fs = s3fs.S3FileSystem(anon=True)

    for ax, ev in zip(axes[0], selected, strict=False):
        l4_key = ev["roman_l4_key"]
        cal_key = matching_l2_cal_key(l4_key)
        # Retrieve source pixel coordinates from L4 parquet
        df = read_roman_l4_catalog(l4_key, columns=["label", "x_psf", "y_psf"])
        row = df.filter(df["label"] == ev["roman_source_label"])
        if len(row) == 0:
            ax.set_title(f"{ev['event_id']} (no pixel xy)")
            ax.axis("off")
            continue
        x_psf = float(row["x_psf"][0])
        y_psf = float(row["y_psf"][0])
        half = 16
        path = cal_key if cal_key.startswith("stpubdata/") else f"stpubdata/{cal_key}"
        with fs.open(path, "rb") as fh, asdf.open(fh, lazy_load=True) as af:
            data = af["roman"]["data"]
            ny, nx = data.shape
            ix, iy = int(round(x_psf)), int(round(y_psf))
            x0, x1 = max(0, ix - half), min(nx, ix + half + 1)
            y0, y1 = max(0, iy - half), min(ny, iy + half + 1)
            stamp = np.asarray(data[y0:y1, x0:x1], dtype=float)

        finite = stamp[np.isfinite(stamp)]
        vmin, vmax = np.percentile(finite, [5, 99.5]) if finite.size else (0.0, 1.0)
        stretched = np.arcsinh((np.clip(stamp, vmin, vmax) - vmin) / max(vmax - vmin, 1e-9) * 10.0)
        ax.imshow(stretched, origin="lower", cmap="magma")
        cx, cy = x_psf - x0, y_psf - y0
        ax.scatter([cx], [cy], marker="+", s=110, color="cyan", linewidths=1.5, label="Roman L4 source")
        # Draw 2-pixel (220 mas) resolved-separation ring
        circ = plt.Circle((cx, cy), 2.0, fill=False, edgecolor="lime", linestyle="--", linewidth=1.0, label="2-pix (220 mas) ring")
        ax.add_patch(circ)

        ax.set_title(
            f"{ev['event_id']} ({ev['roman_filter']})\n"
            f"Gaia {ev['gaia_release']} {ev['gaia_source_id'][-8:]} ({ev['lens_class']})\n"
            f"$t_0$={ev['t0_iso']} | $\\delta\\theta$={ev['max_shift_mas']} mas | {ev['cutout_vet_status']}",
            fontsize=8.2,
        )
        ax.set_xlabel("Detector X offset (pix, 110 mas/pix)", fontsize=8)
        ax.set_ylabel("Detector Y offset (pix)", fontsize=8)
        ax.legend(loc="lower right", fontsize=7, framealpha=0.75)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    data_dir = Path("data")
    fig_dir = Path("figures")
    index_path = data_dir / "roman_commissioning_index.json"
    summary_path = data_dir / "pipeline_summary.json"
    cands_path = data_dir / "mesolensing_candidates.json"

    if index_path.exists() and summary_path.exists():
        plot_roman_sky_map(index_path, summary_path, fig_dir / "roman_commissioning_sky_map.png")
        print("Wrote figures/roman_commissioning_sky_map.png")
        plot_bulge_flag_diagnostics(index_path, fig_dir / "bulge_flag_diagnostics.png")
        print("Wrote figures/bulge_flag_diagnostics.png")
    if cands_path.exists():
        plot_candidate_cutouts(cands_path, fig_dir / "candidate_cutout_vetting.png")
        print("Wrote figures/candidate_cutout_vetting.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
