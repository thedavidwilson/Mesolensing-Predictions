# Process & Pipeline

[← Back to Project Overview](../README.md) · [Results](results.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

## 1. Data Sources & Bandwidth-Smart Roman Access

* **Foreground Lenses (*Gaia* DR4 TAP):** Queries `gaiadr4.gaia_source` (and white-dwarf / ultracool sub-catalogs) for well-measured high-proper-motion lenses ($\mu \ge 25\text{ mas yr}^{-1}$, $\varpi_L / \sigma_{\varpi_L} \ge 5$, `ruwe < 1.4` or NSS-solved orbits) overlapping *Roman* footprints.
* **Background Sources (*Roman* WFI S3 & MAST):** Uses lightweight S3 prefix listings (`s3://stpubdata/roman/public/`, AWS Open Data free egress), `~50 KB` `_wcs.asdf` footprint containment checks (`roman_datamodels`), and `L4/*_cat.parquet` source catalogs queried locally with `polars`. Small `64×64` postage-stamp cutouts are fetched via `astrocut` only around surviving 2027–2029 close-approach pairs.

## 2. Verification & Trajectory Modeling

1. **Linear Cone Pre-Filter:** Select *Gaia* DR4 lenses approaching within $\beta_{\min} \le 1.5''$ of a *Roman* `L4` source during `2026.5–2031.0`.
2. **Exact Parallax & Covariance Propagation (`src/mesolensing_predictions/astrometry.py`):** Propagate full 5-parameter *Gaia* DR4 astrometric covariance and Sun–Earth L2 observer ephemerides to compute $(t_0, \beta_{\min}, \delta\theta_{\max})$ posteriors.
3. **Prior-Discovery Gate:** Run `scripts/check_prior_discovery.py` against **arXiv**, **Zenodo**, and **Skydex** (including published *Gaia* DR3 optical lensing prediction tables) before claiming new events.
4. **Offline Regression Tests:** Analytical Einstein-radius and deflection identities are verified in `tests/` (`uv run pytest -v`).

## 3. Automated AI Model Routing (`model_router.py`)

Each pipeline stage routes through `ModelRouter` with persistent SQLite caching (`data/.llm_cache.sqlite`):

| Pipeline Task | Router Tier | Default Model | Purpose |
| :--- | :--- | :--- | :--- |
| Boilerplate & formatting | `local_draft` | `gemma-4-26b-a4b-it` (Ollama) | Zero-cost local acronym/table drafts |
| Bulk metadata filtering | `batch_triage` | `gemini-3.5-flash-lite` | Fast tabular filtering & Batch API jobs |
| Stamp artifact vs. real source | `vet_decision` | `gemini-decision-1` | Rejecting diffraction-spike false sources |
| Cutout morphology similarity | `embed_multimodal` | `gemini-embedding-2` | Clustering crowded-field PSF blends |
| Archival cross-survey dossiers | `research_synth` | `gemini-4-argon` | Prior lensing-prediction cross-checks |
| Complex synthesis & drafting | `deep_synth` | `gemini-4-neon` | Multi-step scientific synthesis |
| Math & systematics audit | `deep_audit` | `gemini-4-carbon` | Covariance, parallax, & final verification |
| Independent second referee | `external_referee` | Claude / GPT (optional) | Cross-provider methodology critique |

## 4. Reproducibility & Archival Publishing

```powershell
uv sync --all-extras
.\verify.ps1 -PushGitHub
```

Confirmed, peer-reviewed results passing `scripts/check_prior_discovery.py` can be submitted to **Skydex** (`report-astro-discovery`) and/or archived with a DOI on **Zenodo** (`scripts/publish_zenodo.py`).
