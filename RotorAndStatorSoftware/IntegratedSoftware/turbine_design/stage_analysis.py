from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Literal, Optional
import numpy as np
from CoolProp.CoolProp import PropsSI

from .turbine_classes import (
    Rotor,
    Rotor_Thermodynamic_State,
    Stator,
    Stator_Thermodynamic_State,
    Stage,
    StageResult,
)
from . import isentropic_relations as ir



"""
Helpers
"""
def _zeta_from_Y(Y: float, gamma: float, M: float) -> float:
    """
    Pressure-loss coeff -> enthalpy-loss coeff.  zeta = Y / (1 + 0.5*k*M^2).
    """
    # return Y * (1.0 + 0.5 * gamma * M**2)
    g = gamma
    P2_P02 = (1 + (g-1)/2*M**2)**(-g/(g-1))
    P01_P02 = 1 + Y*(1 - P2_P02)          # from Y definition, P02 = 1
    T2_T02  = 1/(1 + (g-1)/2*M**2)
    T2s_T2  = P01_P02**(-(g-1)/g)         # isentropic from P01 to P2
    dh_loss = 1 - T2s_T2                  # (h2-h2s)/(cp*T2)
    ke_ideal = 1/T2_T02 - T2s_T2          # (h01-h2s)/(cp*T2)
    return dh_loss/ke_ideal               # = (h2-h2s)/(h01-h2s)


def _lossy_velocity(V_is, T0, Y, gamma, R, cp, tol=1e-10, maxit=100):
    """Solve for velocity with enthalpy loss.

    h0 = h + V^2/2 ,  h = h_s + 0.5*zeta*V^2   ->   V = V_is / sqrt(1 + zeta)
    zeta depends on M (which depends on V), so fixed-point iterate.
    Returns V, T, M, zeta, converged.
    """
    zeta = Y
    ok = False
    for _ in range(maxit):
        V = V_is / math.sqrt(1.0 + zeta)
        T = T0 - V**2 / (2.0 * cp)
        M = V / math.sqrt(gamma * R * T)
        zeta_new = _zeta_from_Y(Y, gamma, M)
        if abs(zeta_new - zeta) < tol:
            zeta, ok = zeta_new, True
            break
        zeta = zeta_new
    V = V_is / math.sqrt(1.0 + zeta)
    T = T0 - V**2 / (2.0 * cp)
    M = V / math.sqrt(gamma * R * T)
    return V, T, M, zeta, ok


def _area(area, r_mean, h, name):
    if area is not None:
        return area
    if r_mean is None or h is None:
        raise ValueError(f"Need {name} area or (r_mean and h) to compute it")
    return 2.0 * math.pi * r_mean * h

import numpy as np
from scipy.optimize import brentq


def Y_oblique(beta_lower, beta_upper, beta_flow, P02_rel, P2, M2_rel, gamma, no_warn=False):
    """Rotor leading-edge oblique-shock loss coefficient; angles in degrees."""
    if P02_rel <= 0 or P2 <= 0 or M2_rel <= 1 or gamma <= 1:
        raise ValueError("Invalid pressure, Mach number, or gamma.")

    # Positive CCW angles; positive turn denotes compression.
    theta_l = np.deg2rad(beta_flow - beta_lower)
    theta_u = np.deg2rad(beta_upper - beta_flow)

    # Select the compressive side with the larger positive turn.
    turns = [theta_l, theta_u]
    theta = max(turns)

    if theta <= 1e-12:
        return 0.0

    # Mach angle and theta-beta-Mach relation.
    mu = np.arcsin(1.0 / M2_rel)

    def f(sigma):
        Mn2_sq = M2_rel**2 * np.sin(sigma)**2
        return (
            2.0 / np.tan(sigma)
            * (Mn2_sq - 1.0)
            / (M2_rel**2 * (gamma + np.cos(2.0 * sigma)) + 2.0)
            - np.tan(theta)
        )

    # Find the weak-shock root.
    sigmas = np.linspace(mu + 1e-8, np.pi / 2 - 1e-8, 1000)
    roots = [(a, b) for a, b, fa, fb in zip(
        sigmas[:-1], sigmas[1:], [f(s) for s in sigmas[:-1]],
        [f(s) for s in sigmas[1:]]
    ) if fa * fb < 0]

    if not roots:
        # raise ValueError("No attached oblique-shock solution exists.")

        if not no_warn:
            print(f"Warning: No attached oblique-shock solution exists for "
                f"beta_lower={beta_lower:.4f}, beta_upper={beta_upper:.4f}, "
                f"beta_flow={beta_flow:.4f}, P02_rel={P02_rel:.4f}, "
                f"P2={P2:.4f}, M2_rel={M2_rel:.4f}, gamma={gamma:.4f}. "
                f"theta={np.rad2deg(theta):.4f} deg, mu={np.rad2deg(mu):.4f} deg. "
                f"Using normal-shock fallback.")
        return Y_normal_shock(P02_rel, P2, M2_rel, gamma)

    sigma = brentq(f, *roots[0])
    Mn2_sq = M2_rel**2 * np.sin(sigma)**2

    # Static pressure immediately behind the shock.
    P3 = P2 * (1 + 2 * gamma / (gamma + 1) * (Mn2_sq - 1))

    # Relative stagnation pressure ratio across the shock.
    P03_P02 = (
        ((gamma + 1) * Mn2_sq / ((gamma - 1) * Mn2_sq + 2))
        ** (gamma / (gamma - 1))
        * ((gamma + 1) / (2 * gamma * Mn2_sq - (gamma - 1)))
        ** (1 / (gamma - 1))
    )
    P03_rel = P02_rel * P03_P02

    if P03_rel <= P3:
        raise ValueError("P03_rel must exceed P3 for this loss definition.")

    return (P02_rel - P03_rel) / (P03_rel - P3)


def Y_normal_shock(P02_rel, P2, M2_rel, gamma):
    """Normal-shock fallback for detached/blunt leading-edge flow."""
    if P02_rel <= 0 or P2 <= 0 or M2_rel <= 1 or gamma <= 1:
        raise ValueError("Invalid pressure, Mach number, or gamma.")

    M2n_sq = M2_rel**2
    P3 = P2 * (1 + 2 * gamma / (gamma + 1) * (M2n_sq - 1))
    P03_P02 = (
        ((gamma + 1) * M2n_sq / ((gamma - 1) * M2n_sq + 2))
        ** (gamma / (gamma - 1))
        * ((gamma + 1) / (2 * gamma * M2n_sq - (gamma - 1)))
        ** (1 / (gamma - 1))
    )
    P03_rel = P02_rel * P03_P02

    if P03_rel <= P3:
        raise ValueError("Nonpositive loss-coefficient denominator.")

    return (P02_rel - P03_rel) / (P03_rel - P3)


"""
Stage evaluation
"""

def _stage_eval_core(stage: Stage, g: float, R: float, cp: float) -> StageResult:
    """
    Meanline one stage eval
    """

    T01, P01, P2, P3 = stage.T01, stage.P01, stage.P2, stage.P3
    st, ro = stage.stator, stage.rotor
    if not (P3 < P2 < P01):
        raise ValueError("Need P3 < P2 < P01")

    kap = (g - 1.0) / g
    ex = g / (g - 1.0)
    omega = 2.0 * math.pi * stage.rpm / 60.0

    # TODO: replace g and cp with cool prop

    # stator (1 -> 2) 
    T2_is = ir.calc_pres_temp(g, P0=P01, P=P2, T0=T01)['T']
    V2_is = math.sqrt(2.0 * cp * (T01 - T2_is))
    V2, T2, M2, zeta_N, ok_N = _lossy_velocity(V2_is, T01, stage.Y_N, g, R, cp)
    T02 = T01
    P02 = ir.calc_pres_temp(g, P=P2, T0=T02, T=T2)['P0']
    rho2 = P2 / (R * T2)
    a2 = math.radians(stage.alpha2_deg)
    Vx2, Vt2 = V2 * math.cos(a2), V2 * math.sin(a2)

    # rotor inlet (relative frame)
    r2 = ro.r_mean_2 if ro.r_mean_2 is not None else st.r_mean_2
    r3 = ro.r_mean_3 if ro.r_mean_3 is not None else r2
    U2, U3 = omega * r2, omega * r3
    Wt2 = Vt2 - U2
    W2 = math.hypot(Vx2, Wt2)
    beta2 = math.degrees(math.atan2(Wt2, Vx2))
    M2_rel = W2 / math.sqrt(g * R * T2)
    T02_rel = T2 + W2**2 / (2.0 * cp)
    P02_rel = ir.calc_pres_temp(g, P=P2, T0=T02_rel, T=T2)['P0']

    # rotor exit (3)
    T3_is = T2 * (P3 / P2) ** ((g - 1.0) / g)
    T03_rel_is = T02_rel + (U3**2 - U2**2) / (2.0 * cp) # rothalpy
    W3_is = math.sqrt(2.0 * cp * (T03_rel_is - T3_is))
    P03_rel_is = P3 * (T03_rel_is / T3_is) ** ex
    W3, T3, M3_rel, zeta_R, ok_R = _lossy_velocity(W3_is, T03_rel_is, stage.Y_R, g, R, cp)
    T03_rel = T03_rel_is
    P03_rel = ir.calc_pres_temp(g, P=P3, T0=T03_rel, T=T3)['P0']

    b3 = math.radians(stage.beta3_deg) # assume no deviation
    # TODO: for off design add deviation correlation
    Wx3, Wt3 = W3 * math.cos(b3), -W3 * math.sin(b3)
    Vt3 = Wt3 + U3
    V3 = math.hypot(Wx3, Vt3)
    alpha3 = math.degrees(math.atan2(Vt3, Wx3))
    T03 = T3 + V3**2 / (2.0 * cp)
    P03 = ir.calc_pres_temp(g, P=P3, T0=T03, T=T3)['P0']
    M3 = V3 / math.sqrt(g * R * T3)
    rho3 = P3 / (R * T3)

    # mass flow
    A2 = _area(st.area_2, st.r_mean_2, st.h, "stator exit")
    A3 = _area(ro.area_3, ro.r_mean_3, ro.h, "rotor exit")
    mdot2 = rho2 * Vx2 * A2
    mdot3 = rho3 * Wx3 * A3

    # work
    work = cp * (T01 - T03) # h01 - h03
    work_euler = U2 * Vt2 - U3 * Vt3
    mdot = mdot2
    power = mdot * work
    torque = power / omega if omega else float("nan")

    # efficiencies
    # Dixon form: stator loss is referred to the exit via T3/T2
    loss = 0.5 * W3**2 * zeta_R + 0.5 * V2**2 * zeta_N * (T3 / T2)
    eta_tt = 1.0 / (1.0 + loss / work)
    T03_ss = T01 * (P03 / P01) ** kap
    eta_tt_direct = (T01 - T03) / (T01 - T03_ss)
    T3_ss = T01 * (P3 / P01) ** kap
    eta_ts = (T01 - T03) / (T01 - T3_ss) # (h01-h03)/(h01-h3ss)

    # stagnation pressure loss coefficients
    Yp_N = (P01 - P02) / (0.5 * rho2 * V2**2)
    Yp_R = (P02_rel - P03_rel) / (0.5 * rho3 * W3**2)

    # fill your state dataclasses
    s_state = Stator_Thermodynamic_State(
        gamma_1=g, R_1=R, c_p_1=cp, gamma_2=g, R_2=R, c_p_2=cp,
        V1=0.0, V2=V2, V2_is=V2_is, alpha_1=0.0, alpha_2=stage.alpha2_deg,
        M1=0.0, M2=M2,
        P1=P01, P01=P01, T1=T01, T01=T01,
        P2=P2, P2_is=P2, P02=P02, P02_is=P01,
        T2=T2, T2_is=T2_is, T02=T02, T02_is=T01,
        mdot_1=mdot2, mdot_2=mdot2,
        efficiency=(T01 - T2) / (T01 - T2_is), y_loss=stage.Y_N,
    )
    r_state = Rotor_Thermodynamic_State(
        gamma_2=g, R_2=R, c_p_2=cp, gamma_3=g, R_3=R, c_p_3=cp,
        P2=P2, P02=P02, T2=T2, T02=T02, v2=V2,
        P02_rel=P02_rel, T02_rel=T02_rel, w2=W2, u2=U2,
        M2=M2, M2_rel=M2_rel, alpha2=stage.alpha2_deg, beta2=beta2,
        T03_rel=T03_rel, T03_rel_is=T03_rel_is, T3=T3, T3_is=T3_is, T03=T03,
        P03=P03, P03_rel=P03_rel, P03_rel_is=P03_rel_is, P3=P3, P3_is=P3,
        v3=V3, u3=U3, w3=W3, w3_is=W3_is, alpha3=alpha3, beta3=stage.beta3_deg,
        M3=M3, M3_rel=M3_rel,
        mdot_2=mdot2, mdot_3=mdot3, mdot_diff=mdot2 - mdot3,
        efficiency=eta_tt, y_loss=stage.Y_R,
        power_ideal=power / eta_tt, power_actual=power, rpm=stage.rpm,
    )
    st.design_state = s_state
    ro.design_state = r_state

    return StageResult(
        stator_state=s_state, rotor_state=r_state,
        zeta_N=zeta_N, zeta_R=zeta_R, Yp_N=Yp_N, Yp_R=Yp_R,
        eta_tt=eta_tt, eta_tt_direct=eta_tt_direct, eta_ts=eta_ts,
        work=work, work_euler=work_euler, power=power, torque=torque,
        T03=T03, P03=P03, P3ss=P3, T3ss=T3_ss,
        mdot=mdot, mdot_diff=mdot2 - mdot3, converged=ok_N and ok_R,
        extras=dict(U2=U2, U3=U3, Vx2=Vx2, Vx3=Wx3, Vt2=Vt2, Vt3=Vt3,
                    omega=omega, rho2=rho2, rho3=rho3, A2=A2, A3=A3, cp=cp,
                    gamma=g, R=R),
    )

def _stage_eval_reduced(stage: Stage, impulse=True) -> StageResult:
    """
    Stage eval but stator results fixed
    On design analysis -> give predicted meanline
    """
    gamma = stage.gamma
    R = stage.R
    cp = stage.cp
    T01, P01, P2, P3 = stage.T01, stage.P01, stage.P2, stage.P3
    st, ro = stage.stator, stage.rotor
    # if not (P3 <= P2 and P2 < P01):
        # raise ValueError("Need P3 <= P2 < P01")
    if not (P2 < P01):
        raise ValueError("Need P2 < P01")

    g = gamma
    kap = (g - 1.0) / g
    ex = g / (g - 1.0)
    omega = 2.0 * math.pi * stage.rpm / 60.0

    # TODO: replace g and cp with cool prop

    # stator (1 -> 2) 
    V2 = st.design_state.V2_is
    a2 = math.radians(stage.alpha2_deg)
    Vx2, Vt2 = V2 * math.cos(a2), V2 * math.sin(a2)
    T2 = ir.calc_pres_temp(g, P0=P01, P=P2, T0=T01)['T']
    rho2 = P2 / (R * T2) # ideal gas
    P02 = P01
    T02 = T01
    M2 = ir.calc_M_from_P0_P_ratio(gamma=g, P_ratio=P02/P2)

    # rotor inlet (relative frame)
    r2 = ro.r_mean_2 if ro.r_mean_2 is not None else st.r_mean_2
    r3 = ro.r_mean_3 if ro.r_mean_3 is not None else r2
    U2, U3 = omega * r2, omega * r3
    Wt2 = Vt2 - U2
    W2 = math.hypot(Vx2, Wt2)
    beta2 = math.degrees(math.atan2(Wt2, Vx2))
    M2_rel = W2 / math.sqrt(g * R * T2)
    T02_rel = T2 + W2**2 / (2.0 * cp)
    P02_rel = ir.calc_pres_temp(g, P=P2, T0=T02_rel, T=T2)['P0']

    # rotor exit (3)
    # T3_is = T2 * (P3 / P2) ** ((g - 1.0) / g) # isentropic
    # T03_rel_is = T02_rel + (U3**2 - U2**2) / (2.0 * cp) # rothalpy
    # W3_is = math.sqrt(2.0 * cp * (T03_rel_is - T3_is))
    # P03_rel_is = P3 * (T03_rel_is / T3_is) ** ex
    # W3, T3, M3_rel, zeta_R, ok_R = _lossy_velocity(W3_is, T03_rel_is, stage.Y_R, g, R, cp)
    # T03_rel = T03_rel_is
    # P03_rel = ir.calc_pres_temp(g, P=P3, T0=T03_rel, T=T3)['P0']
    
    # rotor exit (3)
    T3_is = T2 * (P3 / P2) ** ((g - 1.0) / g) # isentropic
    T03_rel_is = T02_rel + (U3**2 - U2**2) / (2.0 * cp) # rothalpy
    W3_is = math.sqrt(2.0 * cp * (T03_rel_is - T3_is))
    P03_rel_is = P3 * (T03_rel_is / T3_is) ** ex
    if P3 >= P03_rel_is: 
        raise ValueError("P3 >= P03_rel_is")
    P03_rel = (P03_rel_is + stage.Y_R * P3) / (1.0 + stage.Y_R)   # from K&O Y definition
    T03_rel = T03_rel_is # adiabatic, rothalpy conserved
    T3 = T03_rel * (P3 / P03_rel) ** ((g - 1.0) / g)
    W3 = math.sqrt(2.0 * cp * (T03_rel - T3))
    M3_rel = W3 / math.sqrt(g * R * T3)
    zeta_R = (T3 - T3_is) / (0.5 * W3**2 / cp) # I try to check with other models
    # ok_R = True  # no iteration, so always converged

    if impulse:
        b3 = math.radians(-beta2)
    else:
        b3 = math.radians(stage.beta3_deg) # assume no deviation
    # TODO: for off design add deviation correlation
    Wx3, Wt3 = W3 * math.cos(b3), W3 * math.sin(b3)
    Vt3 = Wt3 + U3
    V3 = math.hypot(Wx3, Vt3)
    alpha3 = math.degrees(math.atan2(Vt3, Wx3))
    T03 = T3 + V3**2 / (2.0 * cp)
    P03 = ir.calc_pres_temp(g, P=P3, T0=T03, T=T3)['P0']
    M3 = V3 / math.sqrt(g * R * T3)
    rho3 = P3 / (R * T3)

    # mass flow
    A2 = _area(st.area_2, st.r_mean_2, st.h, "stator exit")
    A3 = _area(ro.area_3, ro.r_mean_3, ro.h, "rotor exit")
    mdot2 = rho2 * Vx2 * A2
    mdot3 = rho3 * Wx3 * A3

    ok_R = abs(mdot2-mdot3)/mdot2 < 1e-4

    # work
    work = cp * (T01 - T03) # h01 - h03
    work_euler = U2 * Vt2 - U3 * Vt3
    mdot = mdot2
    power = mdot * work
    torque = power / omega if omega else float("nan")

    # efficiencies
    # Dixon form: stator loss is referred to the exit via T3/T2
    zeta_N = 0 # ideal stator, no entalpy loss h2-h2ss = 0
    loss = 0.5 * W3**2 * zeta_R + 0.5 * V2**2 * zeta_N * (T3 / T2)
    eta_tt = 1.0 / (1.0 + loss / work)
    T03_ss = T01 * (P03 / P01) ** kap
    eta_tt_direct = (T01 - T03) / (T01 - T03_ss)
    T3_ss = T01 * (P3 / P01) ** kap
    eta_ts = (T01 - T03) / (T01 - T3_ss) # (h01-h03)/(h01-h3ss)

    # stagnation pressure loss coefficients
    Yp_R = (P02_rel - P03_rel) / (0.5 * rho3 * W3**2)
    Yp_N = 0 # ideal stator, no entalpy loss h2-h2ss = 0

    # fill your state dataclasses
    r_state = Rotor_Thermodynamic_State(
        gamma_2=g, R_2=R, c_p_2=cp, gamma_3=g, R_3=R, c_p_3=cp,
        P2=P2, P02=P02, T2=T2, T02=T02, v2=V2,
        T02_rel_is=T02_rel, P02_rel_is=P02_rel,
        P02_rel=P02_rel, T02_rel=T02_rel, w2=W2, u2=U2,
        M2=M2, M2_rel=M2_rel, alpha2=stage.alpha2_deg, beta2=beta2,
        T03_rel=T03_rel, T03_rel_is=T03_rel_is, T3=T3, T3_is=T3_is, T03=T03,
        P03=P03, P03_rel=P03_rel, P03_rel_is=P03_rel_is, P3=P3, P3_is=P3,
        v3=V3, u3=U3, w3=W3, w3_is=W3_is, alpha3=alpha3, beta3=np.rad2deg(b3),
        M3=M3, M3_rel=M3_rel,
        mdot_2=mdot2, mdot_3=mdot3, mdot_diff=mdot2 - mdot3,
        efficiency=eta_tt, y_loss=stage.Y_R,
        power_ideal=power / eta_tt, power_actual=power, rpm=stage.rpm,
    )
    ro.design_state = r_state

    return StageResult(
        stator_state=st.design_state, rotor_state=r_state,
        zeta_N=zeta_N, zeta_R=zeta_R, Yp_N=Yp_N, Yp_R=Yp_R,
        eta_tt=eta_tt, eta_tt_direct=eta_tt_direct, eta_ts=eta_ts,
        work=work, work_euler=work_euler, power=power, torque=torque,
        T03=T03, P03=P03, P3ss=P3, T3ss=T3_ss,
        mdot=mdot, mdot_diff=mdot2 - mdot3, converged=ok_R,
        extras=dict(U2=U2, U3=U3, Vx2=Vx2, Vx3=Wx3, Vt2=Vt2, Vt3=Vt3,
                    omega=omega, rho2=rho2, rho3=rho3, A2=A2, A3=A3, cp=cp,
                    gamma=g, R=R),
    )



"""
Non-dimensional parameters
"""
def nondimensional_params(stage: Stage, res: StageResult, D: Optional[float] = None,
                          mu: Optional[float] = None,
                          T_ref: float = 288.15, P_ref: float = 101325.0) -> dict:
    """Non-dimensional groups for the stage.

    D      : reference diameter [m]; default = rotor mean diameter at inlet
    mu     : dynamic viscosity at inlet [Pa s]
    N      : rotational speed in rad/s everywhere below
    """
    T01, P01 = res.stator_state.T01, res.stator_state.P01
    st, ro = stage.stator, stage.rotor
    g = stage.gamma
    R = stage.R
    omega = stage.rpm * 2.0 * math.pi / 60.0
    if D is None:
        D = 2.0 * (ro.r_mean_2 if ro.r_mean_2 is not None else st.r_mean_2)
    nu = mu / (P01 / (R * T01))                 # kinematic viscosity at 01
    theta, delta = T01 / T_ref, P01 / P_ref
    U_mean = 0.5 * (res.rotor_state.u2 + res.rotor_state.u3)

    out = {
        "flow_param": res.mdot * math.sqrt(R * T01) / (P01 * D**2),
        "PR_tt": P01 / res.P03,
        "PR_ts": P01 / stage.P3,
        "mech_mach": omega * D / math.sqrt(g * R * T01),
        "Re": omega * D**2 / nu,
        "mdot_corrected": res.mdot * math.sqrt(theta) / delta,
        "N_corrected_rpm": stage.rpm / math.sqrt(theta),
        "stage_loading": res.work / U_mean**2,          # dH / U^2
        "flow_factor_2": res.rotor_state.v2*np.cos(np.radians(res.rotor_state.alpha2)) / res.rotor_state.u2,          # Vx/U at rotor inlet
        "flow_factor_3": res.rotor_state.v3*np.cos(np.radians(res.rotor_state.alpha3)) / res.rotor_state.u3,          # Vx/U at rotor exit
        "D_ref": D,
    }
    for name, row in (("stator", st), ("rotor", ro)):
        out[f"h_D_{name}"] = row.h / D if row.h is not None else None
        out[f"c_D_{name}"] = row.c / D if row.c is not None else None
    return out


"""
Kacker-Okapuu loss
"""
@dataclass
class KOLoss:
    Y: float
    chi_Re: float
    Y_P: float
    Y_shock: float
    Y_S: float
    Y_Tl: float
    Y_Te: float
    K_P: float
    M_in_H: float
    delta_eta_tip: Optional[float] = 0.0   # only for unshrouded blades (not included in Y)
    delta_eta_tip_eta_0: Optional[float] = 0.0  # only for unshrouded blades (not included in Y) delta_eta/delta_eta_0


def kacker_okapuu_loss(
    *,
    ko_data,
    Re: float,
    M_in: float, M_out: float,
    P_in: float, P_out: float,          # static pressures (shock term)
    gamma: float,
    rH_rT: float,                       # hub-to-tip radius ratio
    row: Literal["stator", "rotor"],
    alpha_in_deg: float, alpha_out_deg: float,   # signed, same frame (see below)
    chord: float, axial_chord: float, height: float,
    Y_P_i0: float,                      # zero-incidence profile loss (A-M chart / correlation)
    chi_i: float = 1.0,                 # incidence factor
    chi_AR: float = 1.0,                # aspect-ratio factor
    dE_te: float = 0.0,                 # trailing-edge energy-loss coeff (Delta E_Te)
    alpha_in_prime_deg: Optional[float] = None,  # defaults to alpha_in
    shrouded: bool = False,
    k_eff: Optional[float] = None,      # effective tip clearance k' (shrouded)
    tip_clearance: Optional[float] = None,       # tau (unshrouded)
    eta_0: Optional[float] = None,      # zero-clearance efficiency (unshrouded)
    rT_rm: float = 1.0,                 # r_T / r_m (unshrouded)
) -> KOLoss:
    """Kacker-Okapuu loss: Y = chi_Re*Y_P + Y_S + Y_Tl + Y_Te.

    Angles: signed flow angles from axial, same frame for in and out (so a
    stator is 0 -> +70, a rotor is e.g. +20 -> -60; use relative angles for
    rotors). Then tan(alpha_in)-tan(alpha_out) is the turning term, and the
    mean angle is tan(alpha_m) = 0.5*(tan(in)+tan(out)).
    """
    g = gamma
    a = (g - 1.0) / 2.0
    e = g / (g - 1.0)
    t_in, t_out = (math.tan(math.radians(x)) for x in (alpha_in_deg, alpha_out_deg))
    c_out = math.cos(math.radians(alpha_out_deg))
    c_in_p = math.cos(math.radians(alpha_in_prime_deg if alpha_in_prime_deg is not None
                                   else alpha_in_deg))
    c_m = math.cos(math.atan(0.5 * (t_in + t_out)))
    turn2 = 4.0 * (t_in - t_out) ** 2

    # Reynolds correction (eq. 11)
    if Re <= 2e5:
        chi_Re = (Re / 2e5) ** -0.4
    elif Re < 1e6:
        chi_Re = 1.0
    else:
        chi_Re = (Re / 1e6) ** -0.2

    # Mach factor
    K_P = 1.0 if M_out <= 0.2 else 1.0 - 1.25 * (M_out - 0.2) * (M_in / M_out) ** 2

    # shock loss (eq. 13)
    K = 1.8 if row == "stator" else 5.2
    M_in_H = M_in * (1.0 + K * abs(rH_rT - 1.0) ** 2.2)
    dM = M_in_H - 0.4
    if dM <= 0.0 or M_out <= 0.0:
        Y_shock = 0.0
    else:
        num = 1.0 - (1.0 + a * M_in**2) ** e
        den = 1.0 - (1.0 + a * M_out**2) ** e
        Y_shock = 0.75 * dM**1.75 * rH_rT * (P_in / P_out) * num / den

    # profile loss (eq. 12)
    Y_P = 0.914 * ((2.0 / 3.0) * K_P * chi_i * Y_P_i0 + Y_shock)

    # secondary loss (eq. 14)
    Y_S = (0.04 * (chord / height) * chi_AR * turn2
           * (c_out**2 / c_m) * (c_out / c_in_p)
           * (1.0 - (axial_chord / height) ** 2 * (1.0 - K_P)))

    # trailing-edge loss (eq. 15). NOTE: minus sign inside the bracket; with '+'
    # as typed in your notes the result is negative (a loss can't be < 0).
    if M_out < 1e-6:
        Y_Te = dE_te / (1.0 - dE_te)                     # M_out -> 0 limit
    else:
        d = 1.0 / (1.0 - dE_te) - 1.0
        num = (1.0 - a * M_out**2 * d) ** (-e) - 1.0
        den = 1.0 - (1.0 + a * M_out**2) ** (-e)
        Y_Te = num / den

    # tip leakage
    Y_Tl, d_eta = 0.0, 0.0
    if shrouded:
        if k_eff is None:
            raise ValueError("shrouded=True needs k_eff")
        Y_Tl = (0.37 * (chord / height) * (k_eff / chord) ** 0.78 * turn2
                * c_out**2 / c_m**3)
    elif tip_clearance is not None and eta_0 is not None:
        d_eta = 0.93 * rT_rm * tip_clearance / (height * c_out) * eta_0

    Y = chi_Re * Y_P + Y_S + Y_Tl + Y_Te
    return KOLoss(Y=Y, chi_Re=chi_Re, Y_P=Y_P, Y_shock=Y_shock, Y_S=Y_S,
                  Y_Tl=Y_Tl, Y_Te=Y_Te, K_P=K_P, M_in_H=M_in_H,
                  delta_eta_tip=d_eta)

def nasa_kacker_okapuu_loss(
    *,
    ko_data,
    Re: float,
    M_in: float, M_out: float,
    P_in: float, P_out: float,          # static pressures (shock term)
    gamma: float,
    rH_rT: float,                       # hub-to-tip radius ratio
    row: Literal["stator", "rotor"],
    alpha_in_deg: float, alpha_out_deg: float, # flow angles (signed, same frame for desc)
    beta_in_deg: float, beta_out_deg: float, # metal angles (kind of confusing convention but as KO wrote)
    chord: float, axial_chord: float, height: float, pitch: float,
    te_thickness: float,             # trailing-edge thickness (for dE_te)
    A_t: float,             # throat area (exit)
    t_max: float,            # max thickness (for t_max/c)
    k: float, # tip clearance
    chi_i: float = 1.0,                 # incidence factor
    chi_AR: float = 1.0,                # aspect-ratio factor
    alpha_in_prime_deg: Optional[float] = None,  # defaults to alpha_in
    shrouded: bool = False,
    k_eff: Optional[float] = None,      # effective tip clearance k' (shrouded)
    tip_clearance: Optional[float] = None,       # tau (unshrouded)
    # eta_0: Optional[float] = None,      # zero-clearance efficiency (if shrouded)
    rT_rm: float = 1.0,                 # r_T / r_m (unshrouded)
    use_CFM: bool = True, # use CFM correction for supersonic exit (said to be troublesome tho)
    gamma_2: Optional[float] = None, # if want to vary from in to out 
    debug: bool = False
) -> KOLoss:
    """based on NASA implementation Kacker-Okapuu loss model.

    Angles: signed flow angles from axial, same frame for in and out (so a
    stator is 0 -> +70, a rotor is e.g. +20 -> -60; use relative angles for
    rotors). Then tan(alpha_in)-tan(alpha_out) is the turning term, and the
    mean angle is tan(alpha_m) = 0.5*(tan(in)+tan(out)).

    pitch = s
    M_in = M1 for stator, M2_rel for rotor
    M_out = M2 for stator, M3_rel for rotor
    alpha_in_deg = alpha1 for stator, beta1 for rotor
    alpha_out_deg = alpha2 for stator, beta2 for rotor
    beta_in_deg = blade inlet metal angle
    beta_out_deg = blade exit metal angle
    """

    if debug:
        # print all inputs
        print(f"Re: {Re}, M_in: {M_in}, M_out: {M_out}, P_in: {P_in}, P_out: {P_out}, gamma: {gamma}")
        print(f"rH_rT: {rH_rT}, row: {row}, alpha_in_deg: {alpha_in_deg}, alpha_out_deg: {alpha_out_deg}, beta_in_deg: {beta_in_deg}, beta_out_deg: {beta_out_deg}")
        print(f"chord: {chord}, axial_chord: {axial_chord}, height: {height}, pitch: {pitch}, te_thickness: {te_thickness}, A_t: {A_t}, t_max: {t_max}, k: {k}")
        print(f"chi_i: {chi_i}, chi_AR: {chi_AR}, alpha_in_prime_deg: {alpha_in_prime_deg}, shrouded: {shrouded}, k_eff: {k_eff}, tip_clearance: {tip_clearance}, rT_rm: {rT_rm}, use_CFM: {use_CFM}, gamma_2: {gamma_2}")

    c = chord
    b = axial_chord
    pitch_to_chord = pitch / chord
    h = height
    gamma_2 = gamma if gamma_2 is None else gamma_2
    if row == "stator":
        beta1_rad = np.abs(np.radians(beta_in_deg)) # Metal angle from fig 3
        alpha1_rad = np.abs(np.radians(alpha_in_deg)) # Flow angle
        alpha2_rad = np.abs(np.radians(alpha_out_deg)) # Flow angle at exit which is metal angle
        beta2_rad = alpha2_rad                  
        alpham_rad = (alpha1_rad + alpha2_rad)*0.5
        M1 = M_in
        M2 = M_out
        
        beta1_deg = np.abs(np.degrees(beta1_rad))
        alpha2_deg = np.abs(np.degrees(alpha2_rad))
        Yp_beta0 = ko_data['Fig01_beta0'](float(pitch_to_chord), alpha2_deg)  # when beta1 = 0 
        Yp_beta1_alpha2 = ko_data['Fig02'](float(pitch_to_chord), alpha2_deg) # When beta1 = alpha2
        t_max_c = ko_data['Fig04'](beta1_deg+alpha2_deg)
    else:
        alpha1_rad = np.abs(np.radians(alpha_in_deg)) # Flow angle (relative tho, again weird convention but KO generlized for both Stator and Rotor)
        beta1_rad = np.abs(np.radians(beta_in_deg)) # metal angles are stored as degrees 
        beta2_rad = np.abs((np.radians(beta_out_deg)))
        alpha2_rad = np.abs((np.radians(beta_out_deg))) # Flow angle at exit which is metal angle
        alpham_rad = (beta1_rad + beta2_rad)*0.5
        M1 = M_in 
        M2 = M_out

        beta1_deg = np.abs(np.degrees(beta1_rad))
        alpha2_deg = np.abs(np.degrees(beta2_rad))
        Yp_beta0 = ko_data['Fig01_beta0'](float(pitch_to_chord), alpha2_deg)  # when beta1 = 0 
        Yp_beta1_alpha2 = ko_data['Fig02'](float(pitch_to_chord), alpha2_deg) # When beta1 = alpha2
        t_max_c = ko_data['Fig04'](beta1_deg+alpha2_deg)
    
    ratio = beta1_rad / alpha2_rad
    Yp_amdc = (Yp_beta0 + np.abs(ratio) * ratio * (Yp_beta1_alpha2-Yp_beta0)) * ((t_max_c)/0.2)**(ratio) # Eqn 2, AMDC = Ainley Mathieson Dunham Came
    
    # Shock Loss
    if M1>=0.4: # You'll have imaginary numbers if M1<0.4
        dP_q1_hub = 0.75*(M1-0.4)**1.75 # Eqn 4, this is at the hub
        dP_q1_shock = rH_rT * dP_q1_hub # Eqn 5
        # Eqn 6: convert the inlet-q shock loss to the exit dynamic-head basis using the
        # isentropic dynamic-head fraction q/P0 = 1 - (1 + (gamma-1)/2 M^2)^(-gamma/(gamma-1)).
        # The (-gamma/(gamma-1)) exponent was dropped in the original port and is restored
        # here (cf. the trailing-edge denominator below, which uses it correctly). The
        # spurious static-pressure ratio P1/P2 is removed: the q/P0 terms already carry the
        # per-row total-pressure normalization, so the conversion is the q1/q2 ratio.
        q1_frac = 1-(1+(gamma-1)/2*M1**2)**(-gamma/(gamma-1))
        q2_frac = 1-(1+(gamma_2-1)/2*M2**2)**(-gamma_2/(gamma_2-1))
        Y_shock = dP_q1_shock * q1_frac/q2_frac # Eqn 6
        Y_shock = Y_shock
    else:
        Y_shock = 0
    
    if M2 <= 0.2:
        K1 = 1
    else:
        K1 = 1-1.25*(M2-0.2)
    K2 = (M1/M2)**2 
    Kp = 1-K2*(1-K1)
    
    if (M2>1) and (use_CFM is True):
        CFM = 1+60*(M2-1)**2    # Eqn 9 
    else:
        CFM = 1
    
    Yp = 0.914 * (2/3*Yp_amdc*Kp + Y_shock) # Eqn 8 Subsonic regime 
    if M2>1:
        Yp = Yp*CFM
    
    f_ar = (1-0.25*np.sqrt(2-h/c)) / (h/c) if h/c<=2 else 1/(h/c)
    alpham = np.arctan(0.5*(np.tan(alpha1_rad) - np.tan(alpha2_rad)))
    Cl_sc = 2*(np.tan(alpha1_rad)+np.tan(alpha2_rad))*np.cos(alpham)
    Ys_amdc = 0.0334 *f_ar *np.cos(alpha2_rad)/np.cos(beta1_rad) * (Cl_sc)**2 * np.cos(alpha2_rad)**2 / np.cos(alpham)**3
    # Secondary Loss
    if h>0: # h is calculated from tip clearance. When h is 0 there is no tip clearance  
        K3 = 1/(h/(b))**2       # Fig 13, it's actually bx in the picture which is the axial chord; h is 0 this causes nan
        Ks = 1-K3*(1-Kp)        # Eqn 15
        Ks = max(Ks, 0.0)
        Ys = 1.2*Ys_amdc*Ks     # Eqn 16
        Ys = max(Ys, 0) 
    else:
        K3 = 0
        Ks = 0 
        Ys = 0 
    
    # Trailing Edge
    if np.abs(beta1_deg-np.degrees(beta2_rad))<5: # impulse turbine the inlet and exit angles are the same
        delta_phi2 = ko_data['Fig14_Impulse'](float(te_thickness / A_t))
    else:
        delta_phi2 = ko_data['Fig14_Axial_Entry'](float(te_thickness / A_t))
    
    Ytet = (1-(gamma-1)/2 * M2**2 * (1/(1-delta_phi2)-1)) **(-gamma/(gamma-1)) - 1 # Equation 18
    Ytet = Ytet / (1-(1+(gamma-1)/2*M2**2)**(-gamma/(gamma-1)))
    
    # Tip Clearance
    delta_eta_tip_eta_0 = None
    if k > 0 and shrouded:
        kprime = tip_clearance/(3)**0.42 # Number of seals 
        Ytc = 0.37*c/h * (kprime/c)**0.78 * Cl_sc**2 * np.cos(alpha2_rad)**2 / np.cos(alpham)**3
    elif k > 0:
        Ytc = 0
        delta_eta_tip_eta_0 = 0.93 * rT_rm * k / (h * np.cos(alpha2_rad))
    else:
        Ytc = 0
        
    if Re <= 2E5:
        f_re = (Re/2E5)**-0.4 
    elif Re<1E6:
        f_re = 1 
    else:
        f_re = (Re/1E6)**-0.2
    
    Yt = Yp*f_re + Ys + Ytet + Ytc 
    loss = KOLoss(Y=Yt, chi_Re=f_re, Y_P=Yp, Y_shock=Y_shock, Y_S=Ys,
                  Y_Tl=Ytc, Y_Te=Ytet, K_P=Kp, M_in_H=M1, delta_eta_tip_eta_0=delta_eta_tip_eta_0)
    return loss