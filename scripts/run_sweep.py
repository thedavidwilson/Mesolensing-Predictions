"""CLI runner for the live Gaia x Roman WFI mesolensing commissioning sweep."""

from __future__ import annotations

import argparse
from pathlib import Path

from mesolensing_predictions.pipeline import run_commissioning_sweep


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run the Gaia x Roman WFI 2027-2029 mesolensing prediction sweep."
    )
    parser.add_argument(
        "--programs",
        nargs="*",
        default=None,
        help="Optional explicit Roman public program IDs (e.g. 1054 1053 1019).",
    )
    parser.add_argument(
        "--max-programs",
        type=int,
        default=5,
        help="Maximum number of low-Galactic-latitude Roman programs to sweep (default: 5).",
    )
    parser.add_argument(
        "--max-detectors",
        type=int,
        default=6,
        help="Maximum WFI detectors per program to sweep (default: 6).",
    )
    parser.add_argument(
        "--min-shift-mas",
        type=float,
        default=0.15,
        help="Minimum peak astrometric deflection threshold in mas (default: 0.15).",
    )
    parser.add_argument(
        "--max-beta-mas",
        type=float,
        default=1000.0,
        help="Maximum impact parameter in mas (default: 1000).",
    )
    parser.add_argument(
        "--t-min",
        type=float,
        default=2026.5,
        help="Start of closest-approach window in Julian years (default: 2026.5).",
    )
    parser.add_argument(
        "--t-max",
        type=float,
        default=2031.0,
        help="End of closest-approach window in Julian years (default: 2031.0).",
    )
    parser.add_argument(
        "--coadds",
        action="store_true",
        help="Sweep stacked Roman L4 skycell coadd catalogs instead of single exposures.",
    )
    parser.add_argument(
        "--no-stamps",
        action="store_true",
        help="Skip Roman L2 _cal.asdf postage-stamp pixel vetting.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("data"),
        help="Output directory for JSON/CSV catalogs and summary (default: data).",
    )
    args = parser.parse_args()

    summary = run_commissioning_sweep(
        program_ids=args.programs,
        max_programs=args.max_programs,
        max_detectors_per_program=args.max_detectors,
        use_coadds=args.coadds,
        t_window_min=args.t_min,
        t_window_max=args.t_max,
        min_shift_mas=args.min_shift_mas,
        max_beta_mas=args.max_beta_mas,
        vet_stamps=not args.no_stamps,
        out_dir=args.out_dir,
    )
    f = summary["funnel"]
    print(
        f"Indexed {f['roman_public_programs_indexed']} Roman public programs; "
        f"swept {f['roman_programs_swept']} programs ({f['roman_detectors_swept']} WFI detectors)."
    )
    print(
        f"Gaia backends: {', '.join(summary['gaia_backends_used']) or 'none'} | "
        f"Lenses queried: {f['gaia_lenses_queried']} ({f['gaia_lenses_in_detectors']} in WFI footprints)"
    )
    print(
        f"Roman sources: {f['roman_sources_raw']:,} raw -> {f['roman_sources_clean']:,} clean | "
        f"Linear close pairs: {f['linear_close_pairs']} | "
        f"Unique events (>= {args.min_shift_mas} mas): {f['unique_events_shift_ge_015']} | "
        f"Stamp-vetted clean: {f['stamp_vetted_clean_events']}"
    )
    for ev in summary["top_events"][:10]:
        print(
            f"  {ev['event_id']} | Prog {ev['roman_program']} ({ev['roman_filter']}) | "
            f"Gaia {ev['gaia_release']} {ev['gaia_source_id']} ({ev['lens_class']}, M={ev['lens_mass_msun']} Msun, pi={ev['lens_parallax_mas']} mas) | "
            f"t0={ev['t0_iso']} | beta={ev['beta_min_mas']} mas | "
            f"shift={ev['max_shift_mas']}+/-{ev['max_shift_err_mas']} mas | vet={ev['cutout_vet_status']} (SNR={ev['cutout_peak_snr']})"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
