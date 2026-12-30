# Process & Pipeline

[← Back to Project Overview](../README.md) · [Results](results.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

## 1. Data Sources & Bandwidth-Smart Roman Access

* **Foreground Lenses (*Gaia* DR4 / DR3 via `src/mesolensing_predictions/gaia_client.py`):** Queries `gaiadr4.gaia_source` on ESA *Gaia* TAP (`ref_epoch = J2017.5`) for high-proper-motion lenses ($\mu \ge 25\text{ mas yr}^{-1}$, $\varpi_L / \sigma_{\varpi_L} \ge 5$, `ruwe < 1.4`) with full 5-parameter astrometric covariance matrices, automatically falling back to the CfA VizieR *Gaia* DR3 mirror (`I/355/gaiadr3`, `ref_epoch = J2016.0`) whenever ESA TAP is temporarily unavailable. Every output record explicitly logs the *Gaia* release and reference epoch used. All queries are cached locally in SQLite (`data/cache/archive_cache.sqlite`).
* **Background Sources (*Roman* WFI S3 via `src/mesolensing_predictions/roman_index.py`):** Lists public commissioning programs (`s3://stpubdata/roman/public/`, AWS Open Data free egress), reads `~51 KB` `_wcs.asdf` headers in parallel to map sky coordinates and Galactic latitude, and streams only the required astrometric and PSF-quality columns from `L4/*_cat.parquet` catalogs via anonymous `s3fs` and `polars`.

## 2. Verification, Trajectory Modeling & Cutout Vetting

1. **Catalog Quality & Self-Match Filter (`src/mesolensing_predictions/pipeline.py`):** Retains point-like *Roman* `L4` sources (`is_extended == False`, `det_significance >= 5`, `warning_flags == 0`, `psf_flags == 0`, `ellipticity < 0.45`) and rejects self-matches within `200 mas` of the foreground lens position propagated to the *Roman* observation epoch.
2. **Linear Cone Pre-Filter:** Uses a 3D unit-sphere `cKDTree` and `astropy.coordinates.SkyCoord.spherical_offsets_to` to select pairs approaching within $\beta_{\min} \le 1,000\text{ mas}$ during `2026.5–2031.0`.
3. **Exact L2 Parallax & 5D Covariance Propagation (`src/mesolensing_predictions/astrometry.py`):** Refines closest approach $(t_0, \beta_{\min}, \delta\theta_{\max}, \delta\theta_{\mathrm{resolved}})$ using Sun–Earth L2 barycentric parallax ephemerides (`1.01007x` Earth baseline via `astropy`) and propagates the full $5 \times 5$ *Gaia* covariance matrix, *Roman* `L4` PSF positional errors, and empirical lens mass uncertainties via Monte Carlo sampling.
4. **Roman `L2` Postage-Stamp Vetting:** Extracts a `33x33` pixel stamp around each surviving candidate directly from the matching `L2/*_cal.asdf` detector image via lazy `s3fs` range reads and measures core peak-to-annulus SNR to reject diffraction spikes and edge artifacts.
5. **Prior-Discovery Gate & Offline Tests:** Run `scripts/check_prior_discovery.py` against **arXiv**, **Zenodo**, and **Skydex** before claiming new events, and verify all analytical and synthetic-injection identities offline with `uv run pytest -v`.

## 3. Running the Live Commissioning Sweep

```powershell
uv run python scripts/run_sweep.py --max-programs 5 --max-detectors 4 --min-shift-mas 0.15
```

This writes `data/roman_commissioning_index.json`, `data/mesolensing_candidates.json`, `data/mesolensing_candidates.csv`, and `data/pipeline_summary.json`.

## 4. Automated AI Model Routing (`model_router.py`)

Each optional AI-assisted stage routes through `ModelRouter` with persistent SQLite caching (`data/.llm_cache.sqlite`):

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

## 5. Reproducibility & Archival Publishing

```powershell
uv sync --all-extras
.\verify.ps1 -PushGitHub
```

Confirmed, peer-reviewed results passing `scripts/check_prior_discovery.py` can be submitted to **Skydex** (`report-astro-discovery`) and/or archived with a DOI on **Zenodo** (`scripts/publish_zenodo.py`).
