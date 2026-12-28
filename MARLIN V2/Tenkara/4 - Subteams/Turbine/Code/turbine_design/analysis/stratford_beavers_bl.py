"""
Stratford & Beavers (ARC R. & M. No. 3207) compressible turbulent boundary-layer model.

Computes trailing-edge rotor boundary-layer momentum and displacement thickness deficits
for downstream mixing loss evaluation in `stewart_mixing_loss.py`.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING, Optional, Sequence

import numpy as np
from scipy.optimize import brentq

from . import isentropic_relations as ir

if TYPE_CHECKING:
    from .turbine_classes import BladeGeometry, Stage

_N_PTS = 61
_SUCTION_LENGTH_FACTOR = 1.48
_PRESSURE_LENGTH_FACTOR = 1.18
_OMEGA_VISC = 0.75
_DEFAULT_VISCOSITY = 5.5522e-5


@dataclass
class BoundaryLayerResult:
    """Exit boundary-layer thicknesses for a single surface."""

    theta: float       # momentum thickness [m]
    delta_star: float  # displacement thickness [m]


@dataclass
class RotorBLResult:
    """Passage-normalized rotor boundary-layer deficits at the trailing edge."""

    theta_norm: float       # normalized momentum thickness deficit Theta [-]
    delta_star_norm: float  # normalized displacement thickness deficit Delta* [-]


def _mach_from_area_ratio(area_ratio: float, gamma: float, subsonic: bool = False) -> float:
    """Invert isentropic A/A* for the supersonic or subsonic branch."""
    if area_ratio <= 1.0 + 1e-12:
        return 1.0
    if subsonic:
        return float(
            brentq(lambda M: float(ir.calc_A_ratio(M, gamma)) - area_ratio, 1e-6, 1.0 - 1e-9)
        )
    hi = 15.0
    while float(ir.calc_A_ratio(hi, gamma)) < area_ratio:
        hi *= 2.0
    return float(
        brentq(lambda M: float(ir.calc_A_ratio(M, gamma)) - area_ratio, 1.0 + 1e-9, hi)
    )


def _passage_mach_and_lengths(
    *,
    M_in: float,
    M_out: float,
    gamma: float,
    chord: float,
    pitch: float,
    xs_ax: np.ndarray,
    blade_geom: Optional[BladeGeometry | dict],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build passage Mach distribution and suction/pressure surface arc coordinates."""
    if blade_geom is not None:
        get = blade_geom.get if isinstance(blade_geom, dict) else (lambda k: getattr(blade_geom, k, None))
        xl, yl, xu, yu = get("x_lower"), get("y_lower"), get("x_upper"), get("y_upper")
        if xl is not None and yl is not None and xu is not None and yu is not None:
            xl, yl, xu, yu = (np.asarray(v, dtype=float) for v in (xl, yl, xu, yu))

            pts_l = np.column_stack([xl, yl + pitch])
            widths = np.array([
                np.min(np.hypot(
                    pts_l[:, 0] - xu[np.argmin(np.abs(xu - x0))],
                    pts_l[:, 1] - yu[np.argmin(np.abs(xu - x0))],
                ))
                for x0 in xs_ax
            ])
            a_star = widths[0] / float(ir.calc_A_ratio(M_in, gamma))
            M_ch = np.array([
                _mach_from_area_ratio(max(1.0, w / a_star), gamma, subsonic=(M_in < 1.0))
                for w in widths
            ])
            x_suc = xs_ax * (float(np.sum(np.hypot(np.diff(xu), np.diff(yu)))) / chord)
            x_pre = xs_ax * (float(np.sum(np.hypot(np.diff(xl), np.diff(yl)))) / chord)
            return M_ch, x_suc, x_pre

    M_ch = np.linspace(M_in, M_out, len(xs_ax))
    return M_ch, xs_ax * _SUCTION_LENGTH_FACTOR, xs_ax * _PRESSURE_LENGTH_FACTOR


def stratford_beavers_bl(
    x: Sequence[float],
    mach: Sequence[float],
    T0: float,
    P0: float,
    gamma: float,
    R: float,
    mu0: float,
    r: Optional[Sequence[float]] = None,
) -> BoundaryLayerResult:
    """Evaluate Stratford & Beavers (R. & M. No. 3207) theta and delta* at the trailing edge."""
    x_arr = np.asarray(x, dtype=float)
    M_arr = np.asarray(mach, dtype=float)
    P = np.where(M_arr > 0.0, (M_arr / (1.0 + 0.2 * M_arr * M_arr)) ** 4, 0.0)  # Eq. (3)

    alpha_axi = 6.0 / 5.0  # Sec. 10 & Eq. (19) for b = 1/6
    if r is not None:
        r_arr = np.asarray(r, dtype=float)
        integrand = P * (r_arr ** alpha_axi)
        denom = P[-1] * (r_arr[-1] ** alpha_axi)
    else:
        integrand = P
        denom = P[-1]

    integral_exit = float(
        np.trapezoid(integrand, x_arr) if hasattr(np, "trapezoid") else np.trapz(integrand, x_arr)
    )
    X_exit = integral_exit / denom if denom > 0.0 else 0.0  # Eq. (1b)

    M_e = float(M_arr[-1])
    if X_exit <= 0.0 or M_e <= 0.0:
        return BoundaryLayerResult(theta=0.0, delta_star=0.0)
    T_e = T0 / float(ir.calc_T0_T_ratio(M_e, gamma))
    P_e = P0 / float(ir.calc_P0_P_ratio(M_e, gamma))
    rho_e = P_e / (R * T_e)
    U_e = M_e * math.sqrt(gamma * R * T_e)
    mu_e = mu0 * ((T_e / T0) ** _OMEGA_VISC)
    R_X = (rho_e * U_e * X_exit) / mu_e  # Eq. (4)

    m2 = M_e * M_e
    theta = 0.022 * ((1.0 + 0.16 * m2) ** (-0.60)) * X_exit * (R_X ** (-1.0 / 6.0))  # Eq. (2)
    h_coeff = (0.046 / 0.036) if R_X < 3.0e6 else (0.028 / 0.022)  # Eq. (18a/18b)
    H = h_coeff * ((1.0 + 0.8 * m2) ** 0.44) * ((1.0 + 0.1 * m2) ** 0.70)
    delta_star = H * theta

    return BoundaryLayerResult(theta=float(theta), delta_star=float(delta_star))


def rotor_boundary_layer(
    *,
    T0_rel: float,
    P0_rel_in: float,
    M_in: float,
    M_out: float,
    beta_out_deg: float,
    gamma: float,
    R: float,
    mu0: float,
    chord: float,
    pitch: float,
    height: float,
    r_hub: float,
    r_tip: float,
    blade_geom: Optional[BladeGeometry | dict] = None,
) -> RotorBLResult:
    """Compute passage-normalized Stratford & Beavers BL deficits across blade and endwalls."""
    xs_ax = np.linspace(0.0, chord, _N_PTS)
    M_ch, x_suc, x_pre = _passage_mach_and_lengths(
        M_in=M_in,
        M_out=M_out,
        gamma=gamma,
        chord=chord,
        pitch=pitch,
        xs_ax=xs_ax,
        blade_geom=blade_geom,
    )

    bl_suc = stratford_beavers_bl(x_suc, M_ch, T0_rel, P0_rel_in, gamma, R, mu0)
    bl_pre = stratford_beavers_bl(x_pre, M_ch, T0_rel, P0_rel_in, gamma, R, mu0)

    opening = pitch * math.cos(math.radians(beta_out_deg))
    dstar_2d_norm = (bl_suc.delta_star + bl_pre.delta_star) / opening
    theta_2d_norm = (bl_suc.theta + bl_pre.theta) / opening

    if height > 0.0:
        bl_hub = stratford_beavers_bl(
            xs_ax, M_ch, T0_rel, P0_rel_in, gamma, R, mu0, r=np.full_like(xs_ax, r_hub)
        )
        bl_tip = stratford_beavers_bl(
            xs_ax, M_ch, T0_rel, P0_rel_in, gamma, R, mu0, r=np.full_like(xs_ax, r_tip)
        )
        dstar_ew = (bl_hub.delta_star + bl_tip.delta_star) / height
        theta_ew = (bl_hub.theta + bl_tip.theta) / height
        dstar_norm = 1.0 - (1.0 - dstar_2d_norm) * (1.0 - dstar_ew)
        theta_norm = theta_2d_norm * (1.0 - dstar_ew) + theta_ew * (1.0 - dstar_2d_norm)
    else:
        dstar_norm, theta_norm = dstar_2d_norm, theta_2d_norm

    return RotorBLResult(theta_norm=theta_norm, delta_star_norm=dstar_norm)


def rotor_bl_from_stage(
    stage: Stage,
    *,
    W3_is: float,
    T3_is: float,
    T03_rel_is: float,
    P03_rel_is: float,
    M2_rel: float,
    beta3_deg: float,
    T02_rel: float,
    mu0: Optional[float] = None,
) -> RotorBLResult:
    """Extract rotor inputs from `Stage` and compute Stratford-Beavers BL deficits."""
    ro, st = stage.rotor, stage.stator
    mu_in = mu0 if mu0 is not None else st.sub_params.get("viscosity", _DEFAULT_VISCOSITY)
    mu0_rel = mu_in * ((T02_rel / stage.T01) ** _OMEGA_VISC)
    M3_is = W3_is / math.sqrt(stage.gamma * stage.R * T3_is)
    blade_geom = ro.blade_geometries[0] if ro.blade_geometries else None

    return rotor_boundary_layer(
        T0_rel=T03_rel_is,
        P0_rel_in=P03_rel_is,
        M_in=M2_rel,
        M_out=M3_is,
        beta_out_deg=beta3_deg,
        gamma=stage.gamma,
        R=stage.R,
        mu0=mu0_rel,
        chord=ro.c,
        pitch=ro.pitch,
        height=ro.h,
        r_hub=ro.r_hub_2,
        r_tip=ro.r_2,
        blade_geom=blade_geom,
    )
