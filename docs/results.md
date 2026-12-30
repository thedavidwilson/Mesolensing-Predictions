# Detailed Results & Event Ephemerides

[← Back to Project Overview](../README.md) · [Process & Pipeline](process.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

<!-- sync-assert: data/pipeline_summary.json:funnel.roman_public_programs_indexed=44 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.roman_programs_swept=10 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.roman_detectors_swept=180 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.roman_sources_clean=4414069 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.gaia_lenses_queried=2472 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.linear_close_pairs=71 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.unique_events_shift_ge_015=6 -->
<!-- sync-assert: data/pipeline_summary.json:funnel.stamp_vetted_clean_events=1 -->

## 1. Selection Funnel (180-Detector *Gaia* DR4 × *Roman* WFI Sweep)

The live commissioning sweep (`scripts/run_sweep.py`) indexed all **44** public *Roman* WFI programs with `L4` catalogs on `s3://stpubdata/roman/public/` and cross-matched **180** WFI detectors across 10 dense Galactic Plane, Galactic Bulge, Anticenter, and LMC imaging programs (`1053`, `1019`, `1059`, `1054`, `1093`, `1009`, `1018`, `1006`, `1041`, `1008`) over the `2026.5–2036.0` window ($\beta_{\min} \le 1,500\text{ mas}$, $\delta\theta_{\max} \ge 0.10\text{ mas}$). Foreground lenses were retrieved primarily from live **ESA *Gaia* DR4 TAP** (`gaiadr4.gaia_source`, reference epoch `J2017.5`) with automatic CfA VizieR *Gaia* DR3 fallback, using the expanded nearby white-dwarf / brown-dwarf cut ($\mu \ge 25\text{ mas yr}^{-1}$ or $\mu \ge 15\text{ mas yr}^{-1}$ with $\varpi_L \ge 10\text{ mas}$) and strict crowded-field astrometric quality gates ($\varpi_L / \sigma_{\varpi_L} \ge 5$, $\sigma_{\varpi_L} < 1.0\text{ mas}$, `visibility_periods_used >= 10`, `ruwe < 1.4`).

| Stage | Criteria | Count |
| :--- | :--- | :--- |
| 1. *Roman* WFI Public Programs Indexed | Programs with `L4/*_cat.parquet` on `s3://stpubdata/roman/public/` | 44 |
| 2. *Roman* Dense-Field Sweep | 10 Galactic Plane/Bulge/LMC programs, 180 WFI detectors | 4,414,069 clean PSF sources (4,898,339 raw) |
| 3. *Gaia* Foreground Lenses | Centered on empirical WFI focal plane (`parallax_error < 1.0 mas`) | 2,472 unique lenses (1,051 inside detector footprints) |
| 4. Linear Close-Approach Pairs | `2026.5–2036.0`, $\beta_{\min} \le 1,500\text{ mas}$, non-self-match ($\ge 200\text{ mas}$) | 71 |
| 5. Deflection Threshold Candidates | L2 parallax refined, $\delta\theta_{\max} \ge 0.10\text{ mas}$ | 6 |
| 6. Stamp-Vetted Clean Events | `L2` `_cal.asdf` pixel SNR $\ge 5$, resolved sep $\ge 2.0\text{ pix}$, 12-sector spike vet | 1 |

![Roman WFI Public Commissioning Programs Sky Map](../figures/roman_commissioning_sky_map.png)

## 2. Swept *Roman* Commissioning Programs

| Program | Filter | Obs. Date | Galactic $(l, b)$ | WFI Detectors | *Gaia* Backend | *Gaia* Lenses | Candidates ($\ge 0.10\text{ mas}$) | Stamp-Vetted Clean |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `1053` | `F062` | 2026-09-28 | $(28.14^\circ, +0.43^\circ)$ | 18 | `ESA_Gaia_DR4_TAP` | 302 | 0 | 0 |
| `1019` | `F184` | 2026-11-16 | $(295.61^\circ, +0.45^\circ)$ | 18 | `ESA_Gaia_DR4_TAP` | 176 | 0 | 0 |
| `1059` | `F062` | 2026-10-23 | $(285.65^\circ, +0.68^\circ)$ | 18 | `ESA_Gaia_DR4_TAP` | 570 | 0 | 0 |
| `1054` | `F146` | 2026-09-15 | $(0.67^\circ, -1.40^\circ)$ | 18 | `ESA_Gaia_DR4_TAP` | 325 | 0 | 0 |
| `1093` | `F213` | 2026-10-15 | $(191.93^\circ, -4.68^\circ)$ | 18 | `ESA_Gaia_DR4_TAP` | 213 | 0 | 0 |
| `1009` | `F213` | 2026-10-27 | $(230.53^\circ, +10.48^\circ)$ | 18 | `CfA_VizieR_Gaia_DR3` | 246 | 0 | 0 |
| `1018` | `F146` | 2026-11-17 | $(280.21^\circ, -32.55^\circ)$ | 18 | `ESA_Gaia_DR4_TAP` | 252 | 4 | 1 |
| `1006` | `F213` | 2026-11-09 | $(279.95^\circ, -32.63^\circ)$ | 18 | `ESA_Gaia_DR4_TAP` | 274 | 2 | 0 |
| `1041` | `F062` | 2026-10-18 | $(279.78^\circ, -32.65^\circ)$ | 18 | `ESA_Gaia_DR4_TAP` | 114 | 0 | 0 |
| `1008` | `F213` | 2026-10-24 | $(279.66^\circ, -32.76^\circ)$ | 18 | `CfA_VizieR_Gaia_DR3` | 0 | 0 | 0 |

## 3. Confirmed White-Dwarf Event & Candidate Vetting Table

**Primary clean event (`RM-1018-783488-4127`):** The nearby isolated cool white dwarf `Gaia DR4 4658081462134783488` ($G = 19.35$, $G_{\mathrm{BP}} - G_{\mathrm{RP}} = 1.16$, $M_G = 15.17$, $\varpi = 14.61 \pm 0.18\text{ mas}$ [$68.4\text{ pc}$], $\mu = 305.9\text{ mas yr}^{-1}$, `ruwe = 1.081`) approaches an isolated LMC background star (`RA = 80.6185722°`, `Dec = -69.4481562°`, currently `21.23` WFI pixels away) on **2034-05-03** ($\pm 0.27\text{ yr}$) at $\beta_{\min} = 140.5 \pm 45.4\text{ mas}$, producing a predicted deflection of **$\delta\theta_{\max} = 0.521 \pm 0.270\text{ mas}$** ($P(\delta\theta_{\max} \ge 0.15\text{ mas}) = 99.7\%$; resolved shift at $\ge 2$ WFI pixels $= 0.334\text{ mas}$).

**Quadruple independent confirmation of the background LMC star:**
* *Roman* `1041` (`F062`, `2026-10-18`, `wfi01`): `19.589 AB`, `psf_flags = 0`, `2.9 mas` offset from `1018`.
* *Roman* `1018` (`F146`, `2026-11-17`, `wfi01`): `19.038 AB`, `psf_flags = 0`, `L2` postage-stamp `SNR = 715.1`.
* *Roman* `1008` (`F213`, `2026-10-24`, `wfi16`): `19.257 AB`, `psf_flags = 0`, `6.1 mas` offset from `1018`.
* **VISTA VMC DR6** (`II/375/vmc_dr6`, epoch ~2012–2015, >11-year baseline): `Y = 18.64`, `J = 18.29`, `Ks = 17.42 ± 0.07` Vega (`19.27 AB`, `J - Ks = 0.87` LMC red-giant/red-clump star), stellar morphology (`Cl = -1`), and only **`61 mas`** offset from Nov 2026 *Roman* — ruling out a co-moving binary companion (`~3,600 mas` expected motion).
* **Prior-discovery check** (`scripts/check_prior_discovery.py`): **0** prior hits on arXiv, Zenodo, and Skydex (`reports/prior_discovery_check.json`). A ready-to-submit Skydex draft is staged in [skydex_draft_rm1018-wd4658081462134783488.md](../reports/skydex_draft_rm1018-wd4658081462134783488.md).

| Event ID | Program / Filter | *Gaia* DR4 Lens | Lens Class / Mass | $t_0$ (UTC) | $\beta_{\min}$ (mas) | $\theta_E$ (mas) | $\delta\theta_{\max}$ (mas) | `L2` Stamp Vet Status |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`RM-1018-783488-4127`** | `1018` / `F146` (LMC) | `4658081462134783488` | **WD** ($0.62 \pm 0.12\,M_\odot$) | **2034-05-03** ($\pm 0.27\text{ yr}$) | $140.5 \pm 45.4$ | $8.59 \pm 0.89$ | **$0.521 \pm 0.270$** | **Verified (`clean_stamp_verified`, sep $= 21.23\text{ pix}$, SNR $= 715.1$)** |
| `RM-1018-537280-19933` | `1018` / `F146` (LMC) | `4658176634269537280` | MS ($0.258 \pm 0.031\,M_\odot$) | 2033-10-02 ($\pm 0.39\text{ yr}$) | $2.7 \pm 29.9$ | $3.52 \pm 0.21$ | $1.243 \pm 0.344$ | Rejected (`diffraction_spike_rejected`, SNR $= 8.3$) |
| `RM-1006-860928-86` | `1006` / `F213` (LMC) | `4658179799690860928` | MS ($0.840 \pm 0.101\,M_\odot$) | 2035-03-08 ($\pm 0.15\text{ yr}$) | $323.9 \pm 46.7$ | $10.36 \pm 0.62$ | $0.331 \pm 0.056$ | Rejected (`diffraction_spike_rejected`, SNR $= 2.8$) |
| `RM-1018-085120-6352` | `1018` / `F146` (LMC) | `4658180624326085120` | MS ($0.911 \pm 0.109\,M_\odot$) | 2035-10-12 ($\pm 0.47\text{ yr}$) | $242.9 \pm 48.3$ | $5.56 \pm 0.34$ | $0.127 \pm 0.029$ | Rejected (`diffraction_spike_rejected`, SNR $= 4.8$) |
| `RM-1018-783488-80517` | `1018` / `F146` (LMC) | `4658081462134783488` | WD ($0.62 \pm 0.12\,M_\odot$) | 2032-08-04 ($\pm 0.03\text{ yr}$) | $649.3 \pm 48.8$ | $8.59 \pm 0.84$ | $0.114 \pm 0.023$ | Rejected (`diffraction_spike_rejected`, SNR $= 21.3$) |
| `RM-1006-860928-130` | `1006` / `F213` (LMC) | `4658179799690860928` | MS ($0.840 \pm 0.101\,M_\odot$) | 2032-09-23 ($\pm 0.10\text{ yr}$) | $1017.9 \pm 46.9$ | $10.36 \pm 0.62$ | $0.106 \pm 0.013$ | Rejected (`diffraction_spike_rejected`, SNR $= 1.4$) |

![Roman L2 Postage-Stamp Cutout Vetting](../figures/candidate_cutout_vetting.png)

## 4. Commissioning Data Findings & Next Steps

![Program 1054 Crowded-Field Flag and Depth Diagnostics](../figures/bulge_flag_diagnostics.png)

1. **WFI focal-plane offset from telescope boresight:** *Roman*'s `pointing.ra_v1`/`dec_v1` metadata tracks the telescope V1 boresight, which is offset by `~0.4–0.6 deg` from the WFI focal-plane center. Computing the exact empirical bounding circle from the loaded `L4` detector catalogs increased in-footprint *Gaia* DR4 lenses from `35` to `1,051` across 180 detectors.
2. **Crowded-field `is_extended` & *Gaia* DR4 parallax filtering:** In the Galactic Bulge (`1054`, `wfi01`), `is_extended` flags 90.3% of detections (`17,298 / 19,158`) as extended despite 86.1% having clean `psf_flags == 0` fits. On the *Gaia* DR4 side, requiring $\sigma_{\varpi_L} < 1.0\text{ mas}$ and `visibility_periods_used >= 10` cleanly eliminates spurious faint ($G > 20$) crowded-Bulge parallax solutions.
3. **Commissioning depth vs. Core Community Surveys:** Single commissioning exposures (`1054` `wfi01`, median `17.4 AB`) and commissioning `L4` skycell coadds (`r01054_p_*_cat.parquet`, median `17.8 AB`) do not yet reach the `AB ~ 26–27` depth of deep stacked `GBTDS` and `RGPS` surveys. Automated weekly sweeps (`.github/workflows/roman_sweep.yml`) and `--coadds` mode are ready as deeper Core Community Survey fields become public.
