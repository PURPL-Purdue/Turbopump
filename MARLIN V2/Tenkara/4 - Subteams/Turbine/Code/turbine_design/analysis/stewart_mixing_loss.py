"""
Stewart (1955, NACA TN 3515) compressible wake-mixing pressure-loss model.

Converts trailing-edge boundary-layer momentum and displacement deficits into
stagnation pressure loss `dP0` [Pa] and K&O-basis loss coefficient `Y` for
integration at line 348 of `turbine_design/stage_analysis.py`.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING, Optional

from . import isentropic_relations as ir
from .stratford_beavers_bl import rotor_bl_from_stage

if TYPE_CHECKING:
    from .turbine_classes import Stage


@dataclass
class StewartLoss:
    """Rotor wake-mixing pressure loss from Stewart (1955, NACA TN 3515)."""

    dP0: float            # stagnation pressure drop P0_in - P0_out [Pa]
    Y: float              # K&O-basis loss coefficient (P0_in - P0_out) / (P0_out - P_out) [-]
    P0_out: float         # mixed-out relative stagnation pressure [Pa]
    choked: bool = False  # True if downstream mixing hits choking limit


def stewart_mixing_loss(
    *,
    W_fs: float,
    T_fs: float,
    P_fs: float,
    beta_deg: float,
    gamma: float,
    R: float,
    delta_star_norm: float,
    theta_norm: float,
) -> StewartLoss:
    """Solve 2D compressible mass, momentum, and energy conservation across wake mixing."""
    g = gamma
    cp = ir.calculate_cp(g, R)
    ang = math.radians(beta_deg)
    ca, sa = math.cos(ang), math.sin(ang)
    if ca <= 0.0:
        raise ValueError(f"Flow angle magnitude must be < 90 deg from axial, got {beta_deg}.")

    a2 = math.sqrt(g * R * T_fs)
    M2 = W_fs / a2
    rho2 = P_fs / (R * T_fs)
    T0_2 = T_fs * float(ir.calc_T0_T_ratio(M2, g))
    P0_2 = P_fs * float(ir.calc_P0_P_ratio(M2, g))
    h0 = cp * T0_2

    phi_m = 1.0 - delta_star_norm
    phi_I = 1.0 - delta_star_norm - theta_norm
    if phi_m <= 0.05 or phi_I <= 0.05:
        raise ValueError(f"Blockage too high for physical solution: phi_m={phi_m:.4f}, phi_I={phi_I:.4f}")

    m_flux = rho2 * W_fs * ca * phi_m
    Ix = P_fs + rho2 * W_fs * W_fs * ca * ca * phi_I
    Iy = rho2 * W_fs * W_fs * sa * ca * phi_I

    Wy3 = Iy / m_flux
    B = (2.0 * g / (g + 1.0)) * (Ix / m_flux)
    C = (2.0 * (g - 1.0) / (g + 1.0)) * (h0 - 0.5 * Wy3 * Wy3)
    disc = B * B - 4.0 * C

    choked = disc < 0.0
    sqrt_disc = math.sqrt(max(0.0, disc))
    Wx3 = 0.5 * (B + sqrt_disc) if (M2 * ca) >= 1.0 else 0.5 * (B - sqrt_disc)

    W3 = math.hypot(Wx3, Wy3)
    rho3 = m_flux / Wx3
    P3 = Ix - m_flux * Wx3
    T3 = P3 / (rho3 * R)
    M3 = W3 / math.sqrt(g * R * T3)
    P0_3 = P3 * float(ir.calc_P0_P_ratio(M3, g))

    dP0 = P0_2 - P0_3
    Y = dP0 / (P0_3 - P3)

    return StewartLoss(dP0=dP0, Y=Y, P0_out=P0_3, choked=choked)


def stewart_loss_from_stage(
    stage: Stage,
    *,
    W3_is: float,
    T3_is: float,
    P3: float,
    T03_rel_is: float,
    P03_rel_is: float,
    M2_rel: float,
    beta3_deg: float,
    T02_rel: float,
    mu0: Optional[float] = None,
) -> StewartLoss:
    """Compute rotor Stratford-Beavers + Stewart pressure loss from `Stage` state."""
    bl = rotor_bl_from_stage(
        stage,
        W3_is=W3_is,
        T3_is=T3_is,
        T03_rel_is=T03_rel_is,
        P03_rel_is=P03_rel_is,
        M2_rel=M2_rel,
        beta3_deg=beta3_deg,
        T02_rel=T02_rel,
        mu0=mu0,
    )
    return stewart_mixing_loss(
        W_fs=W3_is,
        T_fs=T3_is,
        P_fs=P3,
        beta_deg=beta3_deg,
        gamma=stage.gamma,
        R=stage.R,
        delta_star_norm=bl.delta_star_norm,
        theta_norm=bl.theta_norm,
    )
