# Mesolensing Predictions: Direct Single-Star Mass Measurements with *Gaia* DR4 × *Roman* WFI

An astronomy research project predicting **2027–2029 astrometric microlensing ("mesolensing")** events by cross-matching high-proper-motion foreground stars, white dwarfs, and brown dwarfs in **ESA *Gaia* Data Release 4** against deep (`AB ~ 26–27`), `0.11''`-resolution near-infrared background star catalogs from the **Nancy Grace Roman Space Telescope** Wide Field Instrument (WFI).

---

## Why This Matters (Plain-English Summary)

We usually weigh a star by watching it orbit another star and applying Kepler's laws. For **isolated** stars—especially single white dwarfs, cool brown dwarfs, old halo stars, and nearby compact remnants—there is no companion to orbit, making model-independent mass measurements exceedingly rare.

General Relativity offers a direct geometric alternative. When a nearby fast-moving foreground star passes nearly in front of a distant background star, the foreground star's gravity bends the background star's light and shifts its apparent sky position by a fraction of a milliarcsecond to several milliarcseconds. Measuring that temporary deflection (**astrometric microlensing**) directly weighs the foreground lens to a few percent, independent of stellar atmosphere or evolutionary models.

Until now, predicted astrometric-microlensing catalogs were limited by optical background catalogs (*Gaia* reaches roughly $G \approx 21$ and misses dust-obscured or faint background sources in the Galactic Plane and Bulge). The **Nancy Grace Roman Space Telescope** images dense stellar fields in the near-infrared (`0.5–2.3 µm`) at `0.11''` pixel scale down to `AB ~ 26–27`, uncovering more than ten times as many usable background sources behind *Gaia* DR4 high-proper-motion lenses across public commissioning fields (`s3://stpubdata/roman/public/`) and the Core Community Surveys (`GBTDS`, `RGPS`, `HLWAS`).

---

## Current Results

> *Initial pipeline scaffold and analytical astrometric-lensing kernel verified offline. Update this section with live event counts as Roman commissioning and Core Community Survey sweeps complete.*

* **Roman commissioning programs indexed:** *TBD* public programs on `s3://stpubdata/roman/public/` screened against *Gaia* DR4 ($\mu > 25\text{ mas yr}^{-1}$)
* **Predicted 2027–2029 mesolensing events ($\delta\theta_{\max} \ge 0.15\text{ mas}$):** *TBD* (see [Results](docs/results.md))
* **Verification status:** Run `.\verify.ps1` locally to execute unit tests, linting, acronym checks, results-sync checks, prose scanning, and deterministic peer-review checks.

---

## Quick Start

```powershell
uv sync --all-extras
.\verify.ps1
```

---

## Explore the Project

* **[Detailed Results & Event Ephemerides](docs/results.md)** — Predicted 2027–2029 closest-approach dates ($t_0$), impact parameters, expected astrometric shifts ($\delta\theta$), and Roman cutout vetting.
* **[Process & Pipeline](docs/process.md)** — *Gaia* DR4 TAP ADQL queries, Roman `L4/*_cat.parquet` S3 cone searches, `astrocut` stamp extraction, and `src/mesolensing_predictions/model_router.py` routing.
* **[The Science](docs/science.md)** — Einstein angular radii, unblended and luminous-lens astrometric centroid shifts, parallax motion, and covariance propagation.
* **[Acronyms & Glossary](docs/acronyms.md)** — Alphabetical guide to every astronomy, survey, and software acronym used in this repository.
* **Skydex Submissions** — *None yet* (author index: [`skydex.org/u/thedavidwilson`](https://skydex.org/u/thedavidwilson)).
