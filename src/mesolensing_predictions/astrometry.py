"""Analytical astrometric-microlensing ("mesolensing") kernel and trajectory solver."""

from __future__ import annotations

import math
from dataclasses import dataclass

# Relativistic constant kappa = 4*G / (c^2 * AU) in milliarcseconds per solar mass
KAPPA_MAS_PER_MSUN = 8.143927


@dataclass(frozen=True)
class MesolensingPrediction:
    """Predicted closest-approach and astrometric deflection metrics for a lens-source pair."""

    t0_jyear: float
    beta_min_mas: float
    theta_e_mas: float
    u_min: float
    max_shift_mas: float


def einstein_radius_mas(
    mass_msun: float,
    parallax_lens_mas: float,
    parallax_source_mas: float = 0.0,
) -> float:
    """Compute angular Einstein radius theta_E in milliarcseconds.

    Returns NaN if mass <= 0 or the source is not behind the lens (pi_rel <= 0).
    """
    pi_rel_arcsec = (parallax_lens_mas - parallax_source_mas) / 1000.0
    if not (
        math.isfinite(mass_msun)
        and math.isfinite(pi_rel_arcsec)
        and mass_msun > 0.0
        and pi_rel_arcsec > 0.0
    ):
        return float("nan")
    return math.sqrt(KAPPA_MAS_PER_MSUN * mass_msun * pi_rel_arcsec)


def unblended_centroid_shift_mas(beta_mas: float, theta_e_mas: float) -> float:
    """Compute unblended background-source astrometric deflection delta_theta(u) in mas.

    Formula: delta_theta = [u / (u^2 + 2)] * theta_E, where u = beta / theta_E.
    Peaks at u = sqrt(2) with theta_E / sqrt(8).
    """
    if not (
        math.isfinite(beta_mas)
        and math.isfinite(theta_e_mas)
        and beta_mas >= 0.0
        and theta_e_mas > 0.0
    ):
        return float("nan")
    u = beta_mas / theta_e_mas
    return (u / (u * u + 2.0)) * theta_e_mas


def predict_linear_encounter(
    *,
    t_ref_jyear: float,
    dra_mas: float,
    ddec_mas: float,
    pm_ra_rel_mas_yr: float,
    pm_dec_rel_mas_yr: float,
    mass_msun: float,
    parallax_lens_mas: float,
    parallax_source_mas: float = 0.0,
) -> MesolensingPrediction:
    """Predict closest-approach epoch t0, impact parameter beta_min, and peak shift.

    `dra_mas`, `ddec_mas` are (source - lens) angular offsets `(Delta alpha*, Delta delta)`
    at `t_ref_jyear`, and `pm_*_rel_mas_yr` are (source - lens) proper motions.
    """
    pm2 = pm_ra_rel_mas_yr**2 + pm_dec_rel_mas_yr**2
    theta_e = einstein_radius_mas(mass_msun, parallax_lens_mas, parallax_source_mas)
    if not (math.isfinite(pm2) and pm2 > 0.0):
        return MesolensingPrediction(
            t0_jyear=float("nan"),
            beta_min_mas=float("nan"),
            theta_e_mas=theta_e,
            u_min=float("nan"),
            max_shift_mas=float("nan"),
        )

    dt = -(dra_mas * pm_ra_rel_mas_yr + ddec_mas * pm_dec_rel_mas_yr) / pm2
    t0 = t_ref_jyear + dt
    bx = dra_mas + dt * pm_ra_rel_mas_yr
    by = ddec_mas + dt * pm_dec_rel_mas_yr
    beta_min = math.hypot(bx, by)

    if not math.isfinite(theta_e) or theta_e <= 0.0:
        return MesolensingPrediction(
            t0_jyear=t0,
            beta_min_mas=beta_min,
            theta_e_mas=float("nan"),
            u_min=float("nan"),
            max_shift_mas=float("nan"),
        )

    u_min = beta_min / theta_e
    # If trajectory crosses inside u = sqrt(2), peak shift during the event reaches theta_E / sqrt(8)
    peak_u = max(u_min, math.sqrt(2.0)) if u_min < math.sqrt(2.0) else u_min
    max_shift = (
        theta_e / math.sqrt(8.0)
        if u_min <= math.sqrt(2.0)
        else unblended_centroid_shift_mas(beta_min, theta_e)
    )
    _ = peak_u
    return MesolensingPrediction(
        t0_jyear=t0,
        beta_min_mas=beta_min,
        theta_e_mas=theta_e,
        u_min=u_min,
        max_shift_mas=max_shift,
    )
