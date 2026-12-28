"""
Stage Evaluation and Loss Convergence
Author: Amanjyoti Mridha
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Literal, Optional
import numpy as np
from CoolProp.CoolProp import PropsSI
from scipy.integrate import cumulative_trapezoid as cumtrapz

from classes import Stage, StageResult, OperatingPoint, Stator, Rotor, Stator_Thermodynamic_State, Rotor_Thermodynamic_State
from gas import gas_dynamics as gd
from gas import isentropic_relations as ir
from .kacker_okapuu import nasa_kacker_okapuu_loss

import math
from typing import Callable, Optional

from ..types import _Num
from ..helpers import _avg

_PROP_TOL = 1e-9
_PROP_MAX_ITER = 50

def compute_row_loss(stage: Stage, state: Stator_Thermodynamic_State | Rotor_Thermodynamic_State, 
                     row: str, *, 
                     ko_data=None, mu=None):
    """
    compute loss for stator or rotor
    """
    if row not in ("stator", "rotor"):
        raise ValueError("row must be 'stator' or 'rotor'")

    is_stator = row == "stator"
    blisk: Stator | Rotor = stage.stator if is_stator else stage.rotor
    if not blisk.meanline_blade_geometry:
        raise ValueError(f"{row} has no meanline blade_geometries")
    bg = blisk.meanline_blade_geometry
    sp = blisk.sub_params or {}

    c, h, pitch = blisk.c, blisk.h, blisk.pitch
    bx = bg.bx
    if bx <= 0.0:
        raise ValueError(f"{row}: blade.bx (axial chord) is not set properly")
    
    for nm, v in (("c", c), ("h", h), ("pitch", pitch)):
        if v is None:
            raise ValueError(f"{row}.{nm} is not set")

    rhub_mean = _avg(blisk.rhub1, blisk.rhub2) if is_stator else _avg(blisk.rhub2, blisk.rhub3)
    rmean_mean = _avg(blisk.rmean1, blisk.rmean2) if is_stator else _avg(blisk.rmean2, blisk.rmean3)
    rtip_mean = _avg(blisk.r1, blisk.r2) if is_stator else _avg(blisk.r2, blisk.r3)
    rH_rT = rhub_mean / rtip_mean
    rT_rm = rtip_mean / rmean_mean

    te_thickness = bg.te_thickness
    if te_thickness is None:
        raise ValueError(f"{row}: set sub_params['te_thickness']")
    if bg.A_t is None:
        raise ValueError(f"{row}: blade_geometries[0].A_t not set")
    throat_opening = bg.A_t / h
    t_max = bg.get_max_thickness()
    t_max = 0.0 if t_max is None else float(t_max)

    k = sp.get("tip_clearance", 0.0) * h if row == "rotor" else 0.0
    shrouded = bool(sp.get("shrouded", False)) if row == "rotor" else False

    # g = stage.gamma
    # R = stage.R

    if row == "stator":
        assert isinstance(state, Stator_Thermodynamic_State)
        M_in = state.M1 if state.M1 is not None else 0.0
        M_out = state.M2
        P_in = state.P1 if state.P1 is not None else state.P01
        P_out = state.P2
        a_in = state.alpha1 if state.alpha1 is not None else 0.0
        a_out = state.alpha2
        V_out, T_out, P_static_out = state.v2, state.T2, state.P2
        g, R = state.gamma2, state.R2
        metal_in, metal_out = blisk.alpha1_metal, blisk.alpha2_metal
    else:
        M_in, M_out = state.M2_rel, state.M3_rel
        P_in, P_out = state.P2, state.P3
        a_in, a_out = state.beta2, state.beta3 # relative flow angles
        V_out, T_out, P_static_out = state.w3, state.T3, state.P3
        g, R = state.gamma_3, state.R_3
        metal_in, metal_out = blisk.beta2_metal, blisk.beta3_metal

    if metal_in is None or metal_out is None:
        raise ValueError(f"{row}: metal angles not set")

    rho_out = P_static_out / (R * T_out)
    Re = rho_out * V_out * c / mu

    return nasa_kacker_okapuu_loss(
        ko_data=ko_data, Re=Re,
        M_in=M_in, M_out=M_out, P_in=P_in, P_out=P_out, gamma=g,
        rH_rT=rH_rT, row=row,
        alpha_in_deg=a_in, alpha_out_deg=a_out,
        beta_in_deg=metal_in, beta_out_deg=metal_out,
        chord=c, axial_chord=bx, height=h, pitch=pitch,
        te_thickness=te_thickness, A_t=throat_opening, t_max=t_max, k=k,
        shrouded=shrouded, tip_clearance=k,
        rT_rm=rT_rm,
        use_CFM=getattr(stage, "use_CFM", True),
    )


def _props(gas, T, P):
    """(gamma, R, cp) of the gas at a station's static T and P."""
    return gas.get_gamma(T, P), gas.get_specific_gas_constant(), gas.get_specific_heat(T, P)



def _stator_eval(stage: Stage, op_point: OperatingPoint, Y_N: float, use_cooling: bool=False):
    st: Stator = stage.stator
    if not st.meanline_blade_geometry:
        raise ValueError(f"{st} has no meanline blade_geometry")
    bg = st.meanline_blade_geometry
    gas = op_point.gas
    T01, P01, P2 = op_point.T01, op_point.P01, op_point.P2
    g1, R1, cp1 = _props(gas, T01, P01)  # station 1 (inlet)

    # Y_N = (P01 - P02)/(P02 - P2) -> P02
    P02 = (P01 + Y_N * P2) / (1.0 + Y_N)
    T02 = T01 # adiabatic

    # station 2 properties depend on T2 -> fixed point on T2
    T2 = T02
    for _ in range(_PROP_MAX_ITER):
        g, R, cp = _props(gas, T2, P2)
        kap = (g - 1.0) / g
        T2_new = T02 * (P2 / P02) ** kap
        done = abs(T2_new - T2) < _PROP_TOL
        T2 = T2_new
        if done:
            break

    V2 = math.sqrt(2.0 * cp * (T02 - T2))
    T2s = T01 * (P2 / P01) ** kap # isentropic from 01 to P2
    zeta_N = (T2 - T2s) / (0.5 * V2**2 / cp) # (h2-h2s)/(0.5 V2^2)
    M2 = V2 / math.sqrt(g * R * T2)
    rho2 = P2 / (R * T2)

    a2 = math.radians(op_point)
    Vx2, Vt2 = V2 * math.cos(a2), V2 * math.sin(a2)
    A2 = _area(st.area_2, st.r_mean_2, st.h, "stator exit")
    mdot2 = rho2 * Vx2 * A2

    prev = st.design_state

    def _p(name, default):
        v = getattr(prev, name, None) if prev is not None else None
        return default if v is None else v

    s = Stator_Thermodynamic_State(
        gamma1=g1, R1=R1, cp1=cp1, gamma2=g, R2=R, cp2=cp,
        v1=_p("v1", 0.0), v2=V2, v2_is=math.sqrt(2.0 * cp * (T01 - T2s)),
        alpha1=_p("alpha1", 0.0), alpha2=op_point.alpha2_deg,
        M1=_p("M1", 0.0), M2=M2,
        P1=_p("P1", P01), P01=P01, T1=_p("T1", T01), T01=T01,
        P2=P2, P2_is=P2, P02=P02, P02_is=P01,
        T2=T2, T2_is=T2s, T02=T02, T02_is=T01,
        mdot1=op_point.mdot, mdot2=mdot2, mdot_diff=None,
        efficiency=(T01 - T2) / (T01 - T2s), y_loss=Y_N,
    )
    kin = dict(zeta_N=zeta_N, rho2=rho2)
    return s, kin


def _rotor_eval(stage: Stage, op_point: OperatingPoint, st_state: Stator_Thermodynamic_State, 
                st_kin: dict, Y_R: float, 
                impulse: bool=False, use_cooling: bool=False):
    st: Stator = stage.stator
    ro: Rotor = stage.rotor
    if not ro.blade_geometries:
        raise ValueError(f"{ro} has no blade_geometries")
    bg = ro.blade_geometries[0]
    gas = op_point.gas
    omega = 2.0 * math.pi * stage.rpm / 60.0
    P3 = stage.P3

    V2, T2, P2 = st_state.V2, st_state.T2, st_state.P2
    P02, T02, M2 = st_state.P02, st_state.T02, st_state.M2
    Vx2, Vt2, rho2 = st_state.vx2(), st_state.vt2, st_kin["rho2"]
    g2, R2, cp2 = st_state.gamma_2, st_state.R_2, st_state.c_p_2  # station 2

    # rotor inlet (relative frame)
    r2 = ro.r_mean_2 if ro.r_mean_2 is not None else st.r_mean_2
    r3 = ro.r_mean_3 if ro.r_mean_3 is not None else r2
    U2, U3 = omega * r2, omega * r3
    Wt2 = Vt2 - U2
    W2 = math.hypot(Vx2, Wt2)
    beta2 = math.degrees(math.atan2(Wt2, Vx2))
    M2_rel = W2 / math.sqrt(g2 * R2 * T2)
    T02_rel = T2 + W2**2 / (2.0 * cp2)
    P02_rel = ir.calc_pres_temp(g2, P=P2, T0=T02_rel, T=T2)["P0"]

    # rotor exit (3): Y_R = (P02rel - P03rel)/(P03rel - P3), rothalpy conserved
    # station 3 properties depend on T3 -> fixed point on T3
    T3 = T2
    for _ in range(_PROP_MAX_ITER):
        g3, R3, cp3 = _props(gas, T3, P3)
        kap = (g3 - 1.0) / g3
        ex = g3 / (g3 - 1.0)

        T3_is = T2 * (P3 / P2) ** kap
        T03_rel_is = T02_rel + (U3**2 - U2**2) / (2.0 * cp3)
        W3_is = math.sqrt(2.0 * cp3 * (T03_rel_is - T3_is))
        P03_rel_is = P3 * (T03_rel_is / T3_is) ** ex
        P03_rel = (P03_rel_is + Y_R * P3) / (1.0 + Y_R)
        T03_rel = T03_rel_is
        T3_new = T03_rel * (P3 / P03_rel) ** kap

        done = abs(T3_new - T3) < _PROP_TOL
        T3 = T3_new
        if done:
            break

    W3 = math.sqrt(2.0 * cp3 * (T03_rel - T3))
    M3_rel = W3 / math.sqrt(g3 * R3 * T3)
    zeta_R = (T3 - T3_is) / (0.5 * W3**2 / cp3)

    b3 = math.radians(-beta2) if impulse else math.radians(stage.beta3_deg)
    Wx3, Wt3 = W3 * math.cos(b3), W3 * math.sin(b3)
    Vt3 = Wt3 + U3
    V3 = math.hypot(Wx3, Vt3)
    alpha3 = math.degrees(math.atan2(Vt3, Wx3))
    T03 = T3 + V3**2 / (2.0 * cp3)
    P03 = ir.calc_pres_temp(g3, P=P3, T0=T03, T=T3)["P0"]
    M3 = V3 / math.sqrt(g3 * R3 * T3)
    rho3 = P3 / (R3 * T3)

    A3 = _area(ro.area_3, ro.r_mean_3, ro.h, "rotor exit")
    mdot3 = rho3 * Wx3 * A3
    mdot2 = st_state.mdot2
    mdot_diff = mdot2 - mdot3

    r_state = Rotor_Thermodynamic_State(
        gamma_2=g2, R_2=R2, c_p_2=cp2, gamma_3=g3, R_3=R3, c_p_3=cp3,
        P2=P2, P02=P02, T2=T2, T02=T02, v2=V2,
        T02_rel_is=T02_rel, P02_rel_is=P02_rel,
        P02_rel=P02_rel, T02_rel=T02_rel, w2=W2, u2=U2,
        M2=M2, M2_rel=M2_rel, alpha2=op_point.alpha2_deg, beta2=beta2,
        T03_rel=T03_rel, T03_rel_is=T03_rel_is, T3=T3, T3_is=T3_is, T03=T03,
        P03=P03, P03_rel=P03_rel, P03_rel_is=P03_rel_is, P3=P3, P3_is=P3,
        v3=V3, u3=U3, w3=W3, w3_is=W3_is, alpha3=alpha3,
        beta3=math.degrees(b3),
        M3=M3, M3_rel=M3_rel,
        mdot_2=mdot2, mdot_3=mdot3, mdot_diff=mdot_diff,
        y_loss=Y_R, rpm=stage.rpm,
    )
    kin = dict(omega=omega, rho3=rho3, A3=A3,
               zeta_R=zeta_R)
    return r_state, kin


def _iterate_loss(eval_fn: Callable, loss_fn: Callable, Y0: float, *,
                  tol=1e-6, max_iter=50, relax=1.0):
    """eval_fn(Y) -> (state, kin); loss_fn(state) -> KOLoss.

    Loop: evaluate row with Y -> compute K&O Y from that result -> relax -> repeat
    Returns (state, kin, ko_loss, Y, converged, history).
    """
    Y = Y0
    history = []
    converged = False
    delta_eta_tc_eta0 = 0.0 # tip clearance loss    
    for it in range(max_iter):
        state, kin = eval_fn(Y)
        ko = loss_fn(state)
        Y_calc = ko.Y
        delta_eta_tc_eta0 = ko.delta_eta_tip_eta_0
        if not math.isfinite(Y_calc):
            raise ValueError(f"K&O loss returned non-finite Y at iteration {it}")
        err = abs(Y_calc - Y)
        history.append((it, Y, Y_calc, err))
        if err < tol:
            converged = True
            break
        Y = Y + relax * (Y_calc - Y)
    kin["delta_eta_tc_eta0"] = delta_eta_tc_eta0
    return state, kin, ko, Y, converged, history

def _iterate_loss_with_tip_clearance(stage: Stage, op_point: OperatingPoint, st_state: Stator_Thermodynamic_State, 
                                     st_kin: dict, impulse: bool, use_cooling: bool, ko_data: dict, 
                                     mu: float, Y_R0: float, *,
                                     tol=1e-6, max_iter=50, relax=1.0):
    """wraps around iterate loss but adds tip clearance loss to the Y value"""
    gas = op_point.gas
    T01, P01 = stage.T01, stage.P01

    r_state, r_kin, ko_R, Y_R, ok_R, hist_R = _iterate_loss(
        lambda Y: _rotor_eval(stage, op_point, st_state, st_kin, Y, impulse, use_cooling=use_cooling),
        lambda s: compute_row_loss(stage, s, "rotor", ko_data=ko_data, mu=mu),
        Y_R0, tol=tol, max_iter=max_iter, relax=relax)

    # iterate to get tip clearance loss
    T03, P03 = r_state.T03, r_state.P03
    g01, _, cp01 = _props(gas, T01, P01)
    g03, _, cp03 = _props(gas, T03, P03)
    g, R = 0.5 * (g01 + g03), gas.get_specific_gas_constant()
    kap = (g - 1.0) / g
    T03_ss = T01 * (P03 / P01) ** kap

    delta_eta_tc_eta0 = r_kin["delta_eta_tc_eta0"]
    eta_tt_0 = (gas.get_enthalpy(T01, P01) - gas.get_enthalpy(T03, P03)) / (gas.get_enthalpy(T01, P01) - gas.get_enthalpy(T03_ss, P03))
    eta_tt_target = eta_tt_0 - r_kin["delta_eta_tc_eta0"] * eta_tt_0

    # print(f"delta_eta_tc_eta0 = {r_kin['delta_eta_tc_eta0']:.6f}, eta_tt_target = {eta_tt_target:.6f}, eta_tt_0 = {eta_tt_0:.6f}")
    if not delta_eta_tc_eta0 <= 0.0:
        Y_tc = 0.01 * Y_R # initial tip clearance loss
        Y_R = Y_R + Y_tc # initial guess for full loss
        for it in range(max_iter):
            ko_R = compute_row_loss(stage, r_state, "rotor", ko_data=ko_data, mu=mu)
            if not math.isfinite(ko_R.Y):
                raise ValueError(f"K&O loss returned non-finite Y at iteration {it}")
            Y_tc = Y_R - ko_R.Y
            r_state, r_kin_new = _rotor_eval(stage, op_point, st_state, st_kin, Y_R, impulse, use_cooling=use_cooling)
            T03, P03 = r_state.T03, r_state.P03
            g03, _, cp03 = _props(gas, T03, P03)
            g, R = 0.5 * (g01 + g03), gas.get_specific_gas_constant()
            kap = (g - 1.0) / g
            T03_ss = T01 * (P03 / P01) ** kap
            eta_tt = (gas.get_enthalpy(T01, P01) - gas.get_enthalpy(T03, P03)) / (gas.get_enthalpy(T01, P01) - gas.get_enthalpy(T03_ss, P03))
            err = eta_tt - eta_tt_target
            hist_R.append((it, Y_R, Y_tc, eta_tt, eta_tt_target, err))
            if abs(err) < tol:
                ok_R = True
                break
            Y_R = Y_R + relax * err
        r_kin = r_kin_new
        r_kin["Y_tc"] = Y_tc
        r_kin["delta_eta_tc_eta0"] = delta_eta_tc_eta0

    return r_state, r_kin, ko_R, Y_R, ok_R, hist_R


def stage_eval_pressure_loss(stage: Stage, op_point: OperatingPoint, 
                             impulse=False, use_cooling=False,
                             ko_data=None, mu=None, iter_loss=True,
                             tol=1e-6, max_iter=50, relax=1.0) -> StageResult:

    gas = op_point.gas
    T01, P01, P2, P3 = stage.T01, stage.P01, stage.P2, stage.P3
    if not (P3 <= P2 and P2 < P01):
        raise ValueError("Need P3 <= P2 < P01")

    Y_N0 = getattr(stage, "Y_N", None)
    Y_R0 = getattr(stage, "Y_R", None)
    Y_N0 = 0.05 if Y_N0 is None else Y_N0
    Y_R0 = 0.05 if Y_R0 is None else Y_R0

    if iter_loss:
        st_state, st_kin, ko_N, Y_N, ok_N, hist_N = _iterate_loss(
            lambda Y: _stator_eval(stage, op_point, Y, use_cooling=use_cooling),
            lambda s: compute_row_loss(stage, s, "stator", ko_data=ko_data, mu=mu),
            Y_N0, tol=tol, max_iter=max_iter, relax=relax)

    else:
        st_state, st_kin = _stator_eval(stage, op_point, Y_N0, use_cooling=use_cooling)
        ko_N, Y_N, ok_N, hist_N = None, Y_N0, True, []
    stage.stator.design_state = st_state

    if iter_loss:
        # r_state, r_kin, ko_R, Y_R, ok_R, hist_R = _iterate_loss(
        #     lambda Y: _rotor_eval(stage, op_point, st_state, st_kin, Y, impulse, use_cooling=use_cooling),
        #     lambda s: compute_row_loss(stage, s, "rotor", ko_data=ko_data, mu=mu),
        #     Y_R0, tol=tol, max_iter=max_iter, relax=relax)

        r_state, r_kin, ko_R, Y_R, ok_R, hist_R = _iterate_loss_with_tip_clearance(
            stage, op_point, st_state, st_kin, impulse, use_cooling, ko_data, mu, Y_R0,
            tol=tol, max_iter=max_iter, relax=relax)
    else:
        r_state, r_kin = _rotor_eval(stage, op_point, st_state, st_kin, Y_R0, impulse, use_cooling=use_cooling)
        ko_R, Y_R, ok_R, hist_R = None, Y_R0, True, []

    # type dec
    st_state : Stator_Thermodynamic_State;
    r_state: Rotor_Thermodynamic_State;

    # unpack
    V2, T2 = st_state.V2, st_state.T2
    Vx2, Vt2, rho2, A2 = st_state.vx2(), st_state.vt2(), st_kin["rho2"], st_kin["A2"]
    zeta_N = st_kin["zeta_N"]
    mdot2 = st_kin["mdot2"]
    U2, U3, omega = r_state.u2, r_state.u3, r_kin["omega"]
    Wx3, Vt3, rho3, A3 = r_state.wx3(), r_state.vt3(), r_kin["rho3"], r_kin["A3"]
    zeta_R = r_kin["zeta_R"]
    W3, T3, T03, P03 = r_state.w3, r_state.T3, r_state.T03, r_state.P03
    mdot3 = r_state.mdot_3

    # stage-level properties: station 01 (inlet) and 03 (rotor exit, total)
    g01, _, cp01 = _props(gas, T01, P01)
    g03, _, cp03 = _props(gas, T03, P03)
    g, R = 0.5 * (g01 + g03), gas.get_specific_gas_constant()
    cp = 0.5 * (cp01 + cp03)  # mean cp over 01 -> 03, so cp*(T01-T03) = dh
    kap = (g - 1.0) / g

    # work
    # work = cp * (T01 - T03) # TODO: use cp(T)
    # work = cp01 * T01 - cp03 * T03
    work = gas.get_enthalpy(T01, P01) - gas.get_enthalpy(T03, P03)  
    work_euler = U2 * Vt2 - U3 * Vt3
    mdot = mdot2
    power = mdot * work
    torque = power / omega if omega else float("nan")

    # horlock efficiencies 
    loss = 0.5 * V2**2 * zeta_N + 0.5 * W3**2 * zeta_R * (T3 / T2)
    eta_tt = 1.0 / (1.0 + loss / work)
    T03_ss = T01 * (P03 / P01) ** kap
    # eta_tt_direct = (T01 - T03) / (T01 - T03_ss)
    eta_tt_direct = (gas.get_enthalpy(T01, P01) - gas.get_enthalpy(T03, P03)) / (gas.get_enthalpy(T01, P01) - gas.get_enthalpy(T03_ss, P03))
    T3_ss = T01 * (P3 / P01) ** kap
    # eta_ts = (T01 - T03) / (T01 - T3_ss) 
    eta_ts = (gas.get_enthalpy(T01, P01) - gas.get_enthalpy(T03, P03)) / (gas.get_enthalpy(T01, P01) - gas.get_enthalpy(T3_ss, P3))

    # other def based on dynamic pressure
    Yp_R = (r_state.P02_rel - r_state.P03_rel) / (0.5 * rho3 * W3**2)
    Yp_N = (P01 - st_state.P02) / (0.5 * rho2 * V2**2)

    # finish state objects
    r_state.efficiency = eta_tt
    r_state.power_ideal = power / eta_tt
    r_state.power_actual = power
    stage.rotor.design_state = r_state

    return StageResult(
        stator_state=st_state, rotor_state=r_state,
        zeta_N=zeta_N, zeta_R=zeta_R, Yp_N=Yp_N, Yp_R=Yp_R,
        eta_tt=eta_tt, eta_tt_direct=eta_tt_direct, eta_ts=eta_ts,
        work=work, work_euler=work_euler, power=power, torque=torque,
        T03=T03, P03=P03, P3ss=P3, T3ss=T3_ss,
        mdot=mdot, mdot_diff=r_state.mdot_diff, converged=bool(ok_N and ok_R),
        extras=dict(U2=U2, U3=U3, Vx2=Vx2, Vx3=Wx3, Vt2=Vt2, Vt3=Vt3,
                    omega=omega, rho2=rho2, rho3=rho3, A2=A2, A3=A3, cp=cp,
                    gamma=g, R=R,
                    Y_N=Y_N, Y_R=Y_R, ko_N=ko_N, ko_R=ko_R,
                    converged_N=ok_N, converged_R=ok_R,
                    loss_history_N=hist_N, loss_history_R=hist_R),
    )

