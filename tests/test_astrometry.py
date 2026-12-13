"""Offline unit tests for mesolensing_predictions.astrometry."""

from __future__ import annotations

import math

from mesolensing_predictions.astrometry import (
    einstein_radius_mas,
    predict_linear_encounter,
    unblended_centroid_shift_mas,
)


def test_einstein_radius_one_solar_mass_at_10_pc() -> None:
    # 1 M_sun at 10 pc (pi_L = 100 mas = 0.1 arcsec) against distant source -> sqrt(8.143927 * 0.1) = 0.90244 mas
    te = einstein_radius_mas(1.0, parallax_lens_mas=100.0, parallax_source_mas=0.0)
    assert math.isclose(te, math.sqrt(0.8143927), rel_tol=1e-6)
    assert math.isnan(einstein_radius_mas(1.0, parallax_lens_mas=5.0, parallax_source_mas=10.0))


def test_unblended_shift_peaks_at_u_sqrt2() -> None:
    te = 10.0
    peak = unblended_centroid_shift_mas(math.sqrt(2.0) * te, te)
    assert math.isclose(peak, te / math.sqrt(8.0), rel_tol=1e-12)
    assert unblended_centroid_shift_mas(0.5 * te, te) < peak
    assert unblended_centroid_shift_mas(3.0 * te, te) < peak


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
