"""Offline unit tests for mesolensing_predictions.pipeline and roman_index."""

from __future__ import annotations

import math

import numpy as np
import polars as pl

from mesolensing_predictions.gaia_client import GaiaLens
from mesolensing_predictions.pipeline import (
    _clean_roman_background_table,
    classify_postage_stamp,
    crossmatch_detector_catalog,
)
from mesolensing_predictions.roman_index import RomanProgramInfo, matching_l2_cal_key


def test_matching_l2_cal_key_maps_correctly() -> None:
    l4 = "roman/public/1054/L4/r0105401001001001001_0001_wfi01_f146_cat.parquet"
    assert matching_l2_cal_key(l4) == (
        "roman/public/1054/L2/r0105401001001001001_0001_wfi01_f146_cal.asdf"
    )
    l4_coadd = "roman/public/1054/L4/r01054_p_v01002001001001_267m27x29y35_f146_cat.parquet"
    assert matching_l2_cal_key(l4_coadd) == (
        "roman/public/1054/L3/r01054_p_v01002001001001_267m27x29y35_f146_coadd.asdf"
    )


def test_classify_postage_stamp_rejects_diffraction_spikes_and_keeps_clean_psf() -> None:
    rng = np.random.default_rng(7)
    yy, xx = np.mgrid[:33, :33]
    # 1. Clean isolated Gaussian PSF (sigma = 1.1 pix, SNR ~ 20)
    clean_stamp = rng.normal(10.0, 1.0, size=(33, 33))
    clean_stamp += 25.0 * np.exp(-0.5 * ((xx - 16) ** 2 + (yy - 16) ** 2) / 1.1**2)
    status, snr, sep_pix, spike_ratio = classify_postage_stamp(clean_stamp, lens_sep_mas=800.0)
    assert status == "clean_stamp_verified"
    assert snr is not None and snr > 10.0
    assert sep_pix is not None and sep_pix > 7.0
    assert spike_ratio is not None and spike_ratio < 4.0

    # 2. Horizontal diffraction spike running through center (like RM-1018-085120-6352)
    spike_stamp = rng.normal(10.0, 1.0, size=(33, 33))
    spike_stamp += 15.0 * np.exp(-0.5 * ((yy - 16) ** 2) / 1.2**2)
    status_sp, _snr_sp, _sep_sp, spike_ratio_sp = classify_postage_stamp(
        spike_stamp, lens_sep_mas=1100.0
    )
    assert status_sp == "diffraction_spike_rejected"
    assert spike_ratio_sp is not None and spike_ratio_sp >= 4.0

    # 3. Blended lens wing (< 2.0 pix separation)
    status_bl, _, _, _ = classify_postage_stamp(clean_stamp, lens_sep_mas=180.0)
    assert status_bl == "blended_lens_wing"


def test_clean_roman_background_table_filters_artifacts() -> None:
    df = pl.DataFrame(
        {
            "label": [1, 2, 3, 4],
            "ra": [268.0, 268.001, 268.002, 268.003],
            "dec": [-29.0, -29.0, -29.0, -29.0],
            "ra_psf": [268.0, 268.001, 268.002, 268.003],
            "dec_psf": [-29.0, -29.0, -29.0, -29.0],
            "is_extended": [False, True, False, False],
            "det_significance": [25.0, 30.0, 2.0, 18.0],
            "warning_flags": [0, 0, 0, 4],
            "psf_flags": [0, 8, 0, 0],
            "ellipticity": [0.05, 0.1, 0.05, 0.05],
        }
    )
    cleaned = _clean_roman_background_table(df)
    assert cleaned["label"].to_list() == [1]


def test_crossmatch_recovers_planted_event_and_rejects_self_match() -> None:
    # Lens at (ra=268.0, dec=-29.0) at J2016.0, moving +200 mas/yr in RA*, 0 in Dec.
    # By J2026.8 (dt=10.8 yr), lens is at dra = +2160 mas.
    # By J2028.5 (dt=12.5 yr), lens is at dra = +2500 mas.
    cos_dec = math.cos(math.radians(-29.0))
    lens = GaiaLens(
        source_id="999000111222333",
        gaia_release="DR3",
        ref_epoch_jyear=2016.0,
        ra_deg=268.0,
        dec_deg=-29.0,
        ra_error_mas=0.05,
        dec_error_mas=0.05,
        parallax_mas=40.0,
        parallax_error_mas=0.06,
        pmra_mas_yr=200.0,
        pmra_error_mas_yr=0.06,
        pmdec_mas_yr=0.0,
        pmdec_error_mas_yr=0.06,
        phot_g_mean_mag=11.0,
        bp_rp=1.2,
        ruwe=1.02,
    )
    # Plant 2 Roman sources:
    # 1) Self-match of lens at Roman epoch 2026.8 (dra = +2160 mas, ddec = 0)
    # 2) True background star at closest approach 2028.5 (dra = +2500 mas, ddec = +80 mas)
    ra_self = 268.0 + (2160.0 / 3.6e6) / cos_dec
    ra_bg = 268.0 + (2500.0 / 3.6e6) / cos_dec
    dec_bg = -29.0 + (80.0 / 3.6e6)

    roman_df = pl.DataFrame(
        {
            "label": [101, 202],
            "ra": [ra_self, ra_bg],
            "dec": [-29.0, dec_bg],
            "ra_psf": [ra_self, ra_bg],
            "dec_psf": [-29.0, dec_bg],
            "ra_psf_err": [1e-6, 1e-6],
            "dec_psf_err": [1e-6, 1e-6],
            "x_psf": [1000.0, 1003.0],
            "y_psf": [1000.0, 1001.0],
            "fwhm": [1.8, 1.9],
            "ellipticity": [0.05, 0.06],
            "sharpness": [0.7, 0.72],
            "roundness1": [0.0, 0.01],
            "is_extended": [False, False],
            "det_significance": [500.0, 40.0],
            "kron_abmag": [11.5, 22.8],
            "warning_flags": [0, 0],
            "psf_flags": [0, 0],
        }
    )
    prog = RomanProgramInfo(
        program_id="1054",
        n_l4_catalogs=18,
        ra_deg=268.0,
        dec_deg=-29.0,
        glon_deg=0.6,
        glat_deg=-1.4,
        optical_element="F146",
        obs_date="2026-10-19",
        sample_wcs_key="",
        sample_l4_keys=[],
    )
    cands, stats = crossmatch_detector_catalog(
        [lens],
        roman_df,
        program=prog,
        l4_key="roman/public/1054/L4/synthetic_wfi01_f146_cat.parquet",
        t_window_min=2026.5,
        t_window_max=2031.0,
        max_beta_mas=500.0,
        min_shift_mas=0.15,
        n_mc_samples=100,
        vet_stamps=False,
    )
    assert stats["roman_sources_clean"] == 2
    assert len(cands) == 1
    ev = cands[0]
    assert ev.roman_source_label == 202
    assert 2028.0 < ev.t0_jyear < 2029.0
    assert ev.beta_min_mas < 150.0
    assert ev.max_shift_mas > 1.0
    assert ev.prob_shift_ge_015 > 0.95
