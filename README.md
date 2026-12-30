# Mesolensing Predictions: Direct Single-Star Mass Measurements with *Gaia* DR4 × *Roman* WFI

An astronomy research project predicting **astrometric microlensing ("mesolensing")** events by cross-matching high-proper-motion foreground stars, white dwarfs, and brown dwarfs in **ESA *Gaia* Data Release 4** against near-infrared background star catalogs from the **Nancy Grace Roman Space Telescope** Wide Field Instrument (WFI).

---

<!-- sync-assert: data/pipeline_summary.json:funnel.roman_public_programs_indexed=44 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.roman_detectors_swept=108 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.roman_sources_clean=2692090 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.gaia_lenses_queried=1838 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.stamp_vetted_clean_events=1 -->

## Why This Matters (Plain-English Summary)

We usually weigh a star by watching it orbit another star and applying Kepler's laws. For **isolated** stars, including single white dwarfs, cool brown dwarfs, old halo stars, and nearby compact remnants, there is no companion to orbit, making model-independent mass measurements rare.

General Relativity offers a direct geometric alternative. When a nearby fast-moving foreground star passes nearly in front of a distant background star, the foreground star's gravity bends the background star's light and shifts its apparent sky position by a fraction of a milliarcsecond to several milliarcseconds. Measuring that temporary deflection (**astrometric microlensing**) directly weighs the foreground lens to a few percent, independent of stellar atmosphere or evolutionary models.

Until now, predicted astrometric-microlensing catalogs were limited by optical background catalogs (*Gaia* reaches roughly $G \approx 21$ and misses dust-obscured or faint background sources in the Galactic Plane and Bulge). The **Nancy Grace Roman Space Telescope** images dense stellar fields in the near-infrared (`0.5–2.3 µm`) at `0.11''` pixel scale down to `AB ~ 26–27` in stacked surveys, uncovering far more usable background sources behind *Gaia* DR4 high-proper-motion lenses across public commissioning fields (`s3://stpubdata/roman/public/`) and the Core Community Surveys (`GBTDS`, `RGPS`, `HLWAS`).

---

## Current Results

* **Roman public commissioning programs indexed:** **44** programs on `s3://stpubdata/roman/public/` with `L4` Parquet catalogs (`data/roman_commissioning_index.json`).
* **Live *Gaia* DR4 × *Roman* WFI commissioning sweep:** **108** WFI detectors across 6 Galactic Plane, Bulge, Anticenter, and LMC programs (`1053`, `1019`, `1059`, `1054`, `1093`, `1018`), cross-matching **2,692,090** clean PSF-fitted *Roman* sources against **1,838** live **ESA *Gaia* DR4** foreground lenses (**775** inside detector footprints).
* **Clean stamp-vetted mesolensing event (`2026.5–2036.0`):** **1** verified isolated white-dwarf event — **`RM-1018-783488-4127`** (`Gaia DR4 4658081462134783488`, $d = 68.4\text{ pc}$, $\mu = 305.9\text{ mas yr}^{-1}$, $t_0 = 2034\text{-}05\text{-}03$, $\beta_{\min} = 140.5 \pm 45.4\text{ mas}$, $\delta\theta_{\max} = 0.521 \pm 0.220\text{ mas}$, $P(\ge 0.15\text{ mas}) = 99.7\%$, `L2` `SNR = 715.1`, 0 prior hits on arXiv/Zenodo/Skydex) — plus 3 diffraction-spike false positives automatically rejected by our 12-sector `L2` stamp vetter (see [Results](docs/results.md)).
* **Verification & automation:** Run `.\verify.ps1 -StrictAcronyms -StrictSync` locally, or rely on `.github/workflows/ci.yml` and the weekly `.github/workflows/roman_sweep.yml` GitHub Actions sweep.

---

## Quick Start

```powershell
uv sync --all-extras
uv run python scripts/run_sweep.py --max-programs 6 --max-detectors 18
uv run python scripts/generate_figures.py
.\verify.ps1 -StrictAcronyms -StrictSync
```

---

## Explore the Project

* **[Detailed Results & Event Ephemerides](docs/results.md)** — Selection funnel, swept *Gaia* DR4 programs, white-dwarf event ephemeris, diagnostic plots, and `L2` cutout vetting outcomes.
* **[Process & Pipeline](docs/process.md)** — *Gaia* DR4/DR3 queries, *Roman* `L4/*_cat.parquet` S3 cone searches, `--coadds` mode, `L2` diffraction-spike vetting, and `src/mesolensing_predictions/model_router.py` routing.
* **[The Science](docs/science.md)** — Einstein angular radii, unblended and luminous-lens astrometric centroid shifts, Sun–Earth L2 parallax motion, and 5D covariance propagation.
* **[Acronyms & Glossary](docs/acronyms.md)** — Alphabetical guide to every astronomy, survey, and software acronym used in this repository.
* **Skydex Submissions** — *None yet* (author index: [`skydex.org/u/thedavidwilson`](https://skydex.org/u/thedavidwilson)).
