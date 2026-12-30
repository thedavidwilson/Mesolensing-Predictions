"""Offline unit tests for mesolensing_predictions.astrometry."""

from __future__ import annotations

import math

import numpy as np

from mesolensing_predictions.astrometry import (
    build_gaia_covariance_matrix,
    einstein_radius_mas,
    estimate_lens_mass_msun,
    luminous_lens_centroid_shift_mas,
    parallactic_offsets_mas,
    point_lens_magnification,
    predict_linear_encounter,
    predict_parallax_encounter,
    propagate_encounter_uncertainties,
    unblended_centroid_shift_mas,
)


def test_einstein_radius_one_solar_mass_at_10_pc() -> None:
    # 1 M_sun at 10 pc (pi_L = 100 mas) -> sqrt(8.143927 * 100) = 28.5376 mas
    te = einstein_radius_mas(1.0, parallax_lens_mas=100.0, parallax_source_mas=0.0)
    assert math.isclose(te, math.sqrt(814.3927), rel_tol=1e-6)
    # 1 M_sun at 1 kpc (pi_L = 1 mas) -> sqrt(8.143927) = 2.85376 mas
    te_1kpc = einstein_radius_mas(1.0, parallax_lens_mas=1.0, parallax_source_mas=0.0)
    assert math.isclose(te_1kpc, math.sqrt(8.143927), rel_tol=1e-6)
    assert math.isnan(einstein_radius_mas(1.0, parallax_lens_mas=5.0, parallax_source_mas=10.0))


def test_unblended_shift_peaks_at_u_sqrt2() -> None:
    te = 10.0
    peak = unblended_centroid_shift_mas(math.sqrt(2.0) * te, te)
    assert math.isclose(peak, te / math.sqrt(8.0), rel_tol=1e-12)
    assert unblended_centroid_shift_mas(0.5 * te, te) < peak
    assert unblended_centroid_shift_mas(3.0 * te, te) < peak


def test_luminous_lens_shift_limits() -> None:
    te = 15.0
    beta = 60.0  # u = 4
    unblended = unblended_centroid_shift_mas(beta, te)
    # Dark lens (g=0) must match unblended exactly
    assert math.isclose(
        luminous_lens_centroid_shift_mas(beta, te, flux_ratio_lens_to_source=0.0),
        unblended,
        rel_tol=1e-12,
    )
    # Luminous lens (g > 0) suppresses blended shift monotonically
    g1 = luminous_lens_centroid_shift_mas(beta, te, flux_ratio_lens_to_source=1.0)
    g10 = luminous_lens_centroid_shift_mas(beta, te, flux_ratio_lens_to_source=10.0)
    assert 0.0 < g10 < g1 < unblended
    # Large-u asymptotic scaling: delta_theta_lum ~ delta_theta_unblended / (1 + g)
    beta_far = 500.0
    u_far_unblended = unblended_centroid_shift_mas(beta_far, te)
    u_far_g3 = luminous_lens_centroid_shift_mas(beta_far, te, flux_ratio_lens_to_source=3.0)
    assert math.isclose(u_far_g3, u_far_unblended / 4.0, rel_tol=1e-2)


def test_point_lens_magnification() -> None:
    # At u = 1 (Einstein ring), A(1) = 3 / sqrt(5) ~ 1.34164
    assert math.isclose(point_lens_magnification(1.0), 3.0 / math.sqrt(5.0), rel_tol=1e-12)
    assert point_lens_magnification(10.0) > 1.0
    assert math.isnan(point_lens_magnification(0.0))


def test_estimate_lens_mass_classes() -> None:
    # Solar-like star at 10 pc (pi=100 mas, G=4.7 -> M_G=4.7 -> ~1.0 M_sun)
    solar = estimate_lens_mass_msun(4.7, parallax_mas=100.0, bp_rp=0.82)
    assert solar.lens_class == "MS"
    assert 0.90 <= solar.mass_msun <= 1.10

    # White dwarf at 10 pc (G=13.0, BP-RP=0.2 -> M_G=13.0 > 5 + 0.5)
    wd = estimate_lens_mass_msun(13.0, parallax_mas=100.0, bp_rp=0.2)
    assert wd.lens_class == "WD"
    assert math.isclose(wd.mass_msun, 0.62, rel_tol=1e-6)

    # Brown dwarf / ultracool dwarf (M_G >= 16)
    bd = estimate_lens_mass_msun(17.5, parallax_mas=100.0, bp_rp=4.5)
    assert bd.lens_class == "BD"
    assert bd.mass_msun < 0.12


def test_predict_linear_encounter_recovers_closest_approach() -> None:
    # Source at (+200 mas, +30 mas) relative to lens at 2026.5; lens moving +100 mas/yr in RA -> rel pm = -100 mas/yr
    pred = predict_linear_encounter(
        t_ref_jyear=2026.5,
        dra_mas=200.0,
        ddec_mas=30.0,
        pm_ra_rel_mas_yr=-100.0,
        pm_dec_rel_mas_yr=0.0,
        mass_msun=0.6,
        parallax_lens_mas=50.0,
        parallax_source_mas=0.5,
    )
    assert math.isclose(pred.t0_jyear, 2028.5, abs_tol=1e-9)
    assert math.isclose(pred.beta_min_mas, 30.0, abs_tol=1e-9)
    assert pred.max_shift_mas > 0.0


def test_zero_proper_motion_returns_nan_not_zero() -> None:
    pred = predict_linear_encounter(
        t_ref_jyear=2026.5,
        dra_mas=50.0,
        ddec_mas=50.0,
        pm_ra_rel_mas_yr=0.0,
        pm_dec_rel_mas_yr=0.0,
        mass_msun=0.6,
        parallax_lens_mas=20.0,
    )
    assert math.isnan(pred.t0_jyear)
    assert math.isnan(pred.max_shift_mas)


def test_parallax_encounter_reduces_to_linear_when_parallax_small() -> None:
    # Very small parallax (0.5 mas) -> parallax encounter nearly identical to linear
    lin = predict_linear_encounter(
        t_ref_jyear=2026.5,
        dra_mas=200.0,
        ddec_mas=50.0,
        pm_ra_rel_mas_yr=-100.0,
        pm_dec_rel_mas_yr=0.0,
        mass_msun=0.6,
        parallax_lens_mas=0.5,
        parallax_source_mas=0.0,
    )
    par = predict_parallax_encounter(
        ra_deg=266.4,
        dec_deg=-29.0,
        t_ref_jyear=2026.5,
        dra_mas=200.0,
        ddec_mas=50.0,
        pm_ra_rel_mas_yr=-100.0,
        pm_dec_rel_mas_yr=0.0,
        mass_msun=0.6,
        parallax_lens_mas=0.5,
        parallax_source_mas=0.0,
    )
    assert math.isclose(par.t0_jyear, lin.t0_jyear, abs_tol=0.02)
    assert math.isclose(par.beta_min_mas, lin.beta_min_mas, abs_tol=1.0)
    assert par.resolved_shift_mas <= par.max_shift_mas + 1e-12


def test_l2_parallax_amplitude_exceeds_earth_by_one_percent() -> None:
    t = np.linspace(2027.0, 2028.0, 36)
    ra_e, dec_e = parallactic_offsets_mas(270.0, -66.5, 100.0, t, observer="Earth")
    ra_l2, dec_l2 = parallactic_offsets_mas(270.0, -66.5, 100.0, t, observer="L2")
    amp_e = float(np.max(np.hypot(ra_e, dec_e)))
    amp_l2 = float(np.max(np.hypot(ra_l2, dec_l2)))
    assert math.isclose(amp_l2 / amp_e, 1.01007, rel_tol=1e-4)


def test_covariance_propagation_produces_consistent_posterior() -> None:
    cov = build_gaia_covariance_matrix(
        ra_error_mas=0.05,
        dec_error_mas=0.05,
        parallax_error_mas=0.06,
        pmra_error_mas_yr=0.07,
        pmdec_error_mas_yr=0.07,
        ra_dec_corr=0.1,
        pmra_pmdec_corr=-0.2,
    )
    assert cov.shape == (5, 5)
    assert np.all(np.linalg.eigvalsh(cov) > 0.0)

    post = propagate_encounter_uncertainties(
        ra_deg=266.4,
        dec_deg=-29.0,
        t_ref_jyear=2026.5,
        dra_mas=200.0,
        ddec_mas=40.0,
        pm_ra_lens_mas_yr=100.0,
        pm_dec_lens_mas_yr=0.0,
        parallax_lens_mas=50.0,
        mass_msun=0.6,
        mass_err_msun=0.06,
        gaia_cov=cov,
        source_ra_err_mas=3.0,
        source_dec_err_mas=3.0,
        include_parallax=True,
        n_samples=200,
        seed=123,
    )
    assert 2027.5 < post.t0_median_jyear < 2029.5
    assert post.t0_err_yr > 0.0
    assert post.beta_min_err_mas > 0.0
    assert post.max_shift_median_mas > 0.5
    assert 0.9 <= post.prob_shift_ge_015 <= 1.0
