# Detailed Results & Event Ephemerides

[← Back to Project Overview](../README.md) · [Process & Pipeline](process.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

<!-- sync-assert: data/pipeline_summary.json:funnel.roman_public_programs_indexed=44 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.roman_programs_swept=6 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.roman_detectors_swept=105 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.roman_sources_clean=2505089 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.gaia_lenses_queried=519 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.linear_close_pairs=27 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.unique_events_shift_ge_015=2 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.stamp_vetted_clean_events=0 -->

## 1. Selection Funnel (Expanded 105-Detector Commissioning Sweep)

The live commissioning sweep (`scripts/run_sweep.py`) indexed all **44** public *Roman* WFI programs with `L4` catalogs on `s3://stpubdata/roman/public/` and cross-matched **105** WFI detectors across 6 dense Galactic Plane, Galactic Bulge, Anticenter, and LMC imaging programs (`1053`, `1019`, `1059`, `1054`, `1093`, `1018`) over the `2026.5–2036.0` window ($\beta_{\min} \le 1,500\text{ mas}$, $\delta\theta_{\max} \ge 0.10\text{ mas}$). Foreground lenses were retrieved from ESA *Gaia* DR4 TAP and CfA VizieR *Gaia* DR3 with full 5-parameter astrometric covariance matrices.

| Stage | Criteria | Count |
| :--- | :--- | :--- |
| 1. *Roman* WFI Public Programs Indexed | Programs with `L4/*_cat.parquet` on `s3://stpubdata/roman/public/` | 44 |
| 2. *Roman* Dense-Field Sweep | 6 Galactic Plane/Bulge/LMC programs, 105 WFI detectors | 2,505,089 clean PSF sources (2,779,100 raw) |
| 3. *Gaia* Foreground Lenses | $\mu \ge 25\text{ mas yr}^{-1}$, $\varpi_L / \sigma_{\varpi_L} \ge 5$, `ruwe < 1.4` | 519 unique lenses (554 detector overlaps) |
| 4. Linear Close-Approach Pairs | `2026.5–2036.0`, $\beta_{\min} \le 1,500\text{ mas}$, non-self-match ($\ge 200\text{ mas}$) | 27 |
| 5. Deflection Threshold Candidates | L2 parallax refined, $\delta\theta_{\max} \ge 0.10\text{ mas}$ | 2 |
| 6. Stamp-Vetted Clean Events | `L2` `_cal.asdf` local annulus SNR $\ge 5$ and resolved separation $\ge 2.0$ WFI pixels | 0 |

![Roman WFI Public Commissioning Programs Sky Map](../figures/roman_commissioning_sky_map.png)

## 2. Swept *Roman* Commissioning Programs

| Program | Filter | Obs. Date | Galactic $(l, b)$ | WFI Detectors | *Gaia* Lenses | Candidates ($\ge 0.10\text{ mas}$) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `1053` | `F062` | 2026-09-28 | $(28.14^\circ, +0.43^\circ)$ | 18 | 86 | 0 |
| `1019` | `F184` | 2026-11-16 | $(295.61^\circ, +0.45^\circ)$ | 18 | 82 | 0 |
| `1059` | `F062` | 2026-10-23 | $(285.65^\circ, +0.68^\circ)$ | 18 | 167 | 0 |
| `1054` | `F146` | 2026-09-15 | $(0.67^\circ, -1.40^\circ)$ | 18 | 65 | 1 |
| `1093` | `F213` | 2026-10-15 | $(191.93^\circ, -4.68^\circ)$ | 17 | 54 | 0 |
| `1018` | `F146` | 2026-11-17 | $(280.21^\circ, -32.55^\circ)$ | 16 | 65 | 1 |

## 3. Candidate Vetting Table & Cutouts

| Event ID | Program / Filter | *Gaia* Lens | Lens Class / Mass | $t_0$ (UTC) | $\beta_{\min}$ (mas) | $\theta_E$ (mas) | $\delta\theta_{\max}$ (mas) | `L2` Stamp Vet Status |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `RM-1018-085120-6352` | `1018` / `F146` (LMC) | `4658180624326085120` | MS ($0.907 \pm 0.109\,M_\odot$) | 2035-10-11 ($\pm 0.47\text{ yr}$) | $240.8 \pm 47.3$ | $5.60 \pm 0.38$ | $0.130 \pm 0.030$ | Rejected (`low_snr_rejected`, sep $= 10.84\text{ pix}$, annulus SNR $= 4.8$; `L2` cutout confirms horizontal diffraction spike from bright $G=12.2$ lens) |
| `RM-1054-389568-9525` | `1054` / `F146` (Bulge) | `4062606580309389568` | MS ($0.544 \pm 0.065\,M_\odot$) | 2033-03-08 ($\pm 1.51\text{ yr}$) | $97.3 \pm 50.5$ | $3.27 \pm 0.21$ | $0.109 \pm 0.068$ | Rejected (`blended_lens_wing`, sep $= 1.95\text{ pix}$, `fwhm = 0.34 pix`, SNR $= 23.6$) |

![Roman L2 Postage-Stamp Cutout Vetting](../figures/candidate_cutout_vetting.png)

## 4. Commissioning Data Findings & Next Steps

![Program 1054 Crowded-Field Flag and Depth Diagnostics](../figures/bulge_flag_diagnostics.png)

1. **Crowded-field `is_extended` behavior:** In the Galactic Bulge (`1054`, `wfi01`), *Roman*'s segmentation-based `is_extended` flag marks 90.3% of detections (`17,298 / 19,158`) as extended due to neighboring PSF overlap, whereas 86.1% (`16,494`) succeed cleanly in PSF fitting (`psf_flags == 0`). Filtering on `psf_flags == 0` and `warning_flags == 0` recovers the full crowded-field background stellar sample.
2. **Commissioning exposure & skycell coadd depth vs. Core Community Surveys:** Single commissioning exposures (`1054` `wfi01`, median `17.4 AB`) and commissioning `L4` skycell coadds (`r01054_p_*_cat.parquet`, median `17.8 AB`) do not yet reach the `AB ~ 26–27` depth of deep stacked `GBTDS` and `RGPS` surveys. Automated weekly sweeps (`.github/workflows/roman_sweep.yml`) are configured to re-index `s3://stpubdata/roman/public/` as deeper Core Community Survey fields become public.
