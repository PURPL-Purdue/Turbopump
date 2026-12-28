"""
Radial equilibrium calculations for turbine design (I base this off my homework 2 work)
Author: Amanjyoti Mridha
"""

import inspect
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from .turbine_classes import (
    Rotor,
    Rotor_Thermodynamic_State,
    Stator,
    Stator_Thermodynamic_State,
    Stage,
    StageResult,
    OperatingPoint,
    RadialEquilibriumParams,
    RadialEquilibriumType
)

from .stage_analysis import stage_eval_pressure_loss
from .stage_analysis_functions import plot_velocity_triangles

_TOL = 1e-9
_MAX_ITER = 50


"""
ISRE
"""
def isre(v_t, r, isre_constant):
    """
    isentropic radial equilibrium equations
    """
    drv_t_dr = np.gradient(v_t * r, r)
    v_t_r = v_t / r
    rhs = -v_t_r * drv_t_dr
    rhs = cumulative_trapezoid(rhs, r, initial=0.0)
    v_a = np.sqrt(np.maximum(2.0 * (rhs + isre_constant), 0.0))
    return v_a


"""
temperature-dependent gas helpers (vectorize over span)
"""
class _Props:
    def __init__(self, gas):
        self.gamma = np.vectorize(gas.get_gamma, otypes=[float])
        self.cp = np.vectorize(gas.get_specific_heat, otypes=[float])
        self.h = np.vectorize(gas.get_enthalpy, otypes=[float])
        self.R = gas.get_specific_gas_constant()


def _T_from_h(pr, h, P, T_guess):
    """Newton on h(T, P) = h  (dh/dT = cp)."""
    T = np.array(np.broadcast_to(T_guess, np.shape(h)), dtype=float)
    for _ in range(_MAX_ITER):
        dT = (h - pr.h(T, P)) / pr.cp(T, P)
        T = T + dT
        if np.max(np.abs(dT)) < _TOL:
            break
    return T


def _static_from_total(pr, T0, P0, v):
    """h(T) = h0 - v^2/2 ; P = P0 (T/T0)^(g/(g-1)) with g at the static station."""
    v = np.asarray(v, dtype=float)
    T0 = T0 * np.ones_like(v)
    P0 = P0 * np.ones_like(v)
    h0 = pr.h(T0, P0)
    T, P = T0.copy(), P0.copy()
    for _ in range(_MAX_ITER):
        T_new = _T_from_h(pr, h0 - 0.5 * v**2, P, T)
        g = pr.gamma(T_new, P)
        P_new = P0 * (T_new / T0) ** (g / (g - 1.0))
        done = np.max(np.abs(T_new - T)) < _TOL and np.max(np.abs(P_new - P) / P0) < _TOL
        T, P = T_new, P_new
        if done:
            break
    return T, P


def _total_from_static(pr, T, P, v):
    """Inverse of the above (used for the rotor-inlet relative total state)."""
    g = pr.gamma(T, P)
    h0 = pr.h(T, P) + 0.5 * np.asarray(v, dtype=float) ** 2
    T0 = _T_from_h(pr, h0, P, T)
    P0 = P * (T0 / T) ** (g / (g - 1.0))
    return T0, P0, h0


def _fzero(f, x0, dx_frac=0.01, grow=1.6, max_expand=60):
    """Bracket search around x0 (like MATLAB fzero) then brentq."""
    f0 = f(x0)
    if f0 == 0.0:
        return x0
    dx = dx_frac * abs(x0) if x0 != 0 else dx_frac
    for _ in range(max_expand):
        for x1 in (x0 - dx, x0 + dx):
            f1 = f(x1)
            if np.sign(f1) != np.sign(f0):
                return brentq(f, min(x0, x1), max(x0, x1), xtol=1e-12, rtol=1e-12)
        dx *= grow
    raise RuntimeError("could not bracket the ISRE constant")


"""
v_t distribution
"""
def _default_fixed_alpha(r, v_a, alpha_deg):
    return v_a * np.tan(np.radians(alpha_deg))


def _call_vt(func, r, v_a, alpha_deg):
    """func may be f(r) or f(r, v_a, alpha_deg)."""
    n = len(inspect.signature(func).parameters)
    return np.asarray(func(r) if n == 1 else func(r, v_a, alpha_deg), dtype=float)


def _vt_va(func, fixed_alpha, r, C, va_guess, alpha_deg):
    if fixed_alpha:
        va_g = np.full_like(r, va_guess)
        vt = _call_vt(func, r, va_g, alpha_deg)
        va = isre(vt, r, C)
        for _ in range(200):
            if np.max(np.abs(va - va_g)) <= 1e-6:
                break
            va_g = va
            vt = _call_vt(func, r, va_g, alpha_deg)
            va = isre(vt, r, C)
    else:
        vt = _call_vt(func, r, None, None)
        va = isre(vt, r, C)
    return vt, va


def _annulus_areas(r):
    dr = (r[-1] - r[0]) / (len(r) - 1)
    lo = np.clip(r - dr / 2, r[0], r[-1])
    hi = np.clip(r + dr / 2, r[0], r[-1])
    return np.pi * (hi**2 - lo**2)


def _span(r_hub, r_mean, h):
    hub = r_hub if r_hub is not None else r_mean - 0.5 * h
    return hub, hub + h


"""
result container
"""
@dataclass
class RadialEquilibriumResult:
    meanline: StageResult
    st2: dict = field(default_factory=dict) # stator exit / rotor inlet, per span station
    st3: dict = field(default_factory=dict) # rotor exit, per span station
    m_dot: float = float("nan")
    m_dot_residual: float = float("nan")
    deg_reaction: np.ndarray = None
    delta_h0: np.ndarray = None # [kJ/kg] Euler work
    isre_2: np.ndarray = None
    isre_3: np.ndarray = None
    isre_const_2: float = float("nan")
    isre_const_3: float = float("nan")
    idx: tuple = () # hub, mid, tip indices


"""
radial equilibrium analysis
"""
def stage_design_radial_eqbm(stage: Stage, op_point: OperatingPoint, num_stations=10,
                             impulse=False,
                             ko_data=None, mu=None, iter_loss=True,
                             tol=1e-6, max_iter=50, relax=1.0,
                             re_params: RadialEquilibriumParams = None,
                             plot=True,
                             result: StageResult=None) -> RadialEquilibriumResult:
    """
    Take the stage operating point selected from meanline design
    and perform radial equilibrium analysis to get the spanwise
    distribution assuming constant loss along the stator and rotor
    as KO i think is a meanline only model

    Loss assumption: stator total pressure P02 is uniform and equal to the
    meanline value; the rotor relative total pressure drop (P02_rel - P03_rel)
    is the meanline value at every span station
    """
    if re_params is None or re_params.re_type == RadialEquilibriumType.NONE:
        raise ValueError("re_params with a radial equilibrium type is required")
    fixed_alpha = re_params.re_type == RadialEquilibriumType.FIXED_ALPHA
    f2 = re_params.v2_t_function or (_default_fixed_alpha if fixed_alpha else None)
    f3 = re_params.v3_t_function or (_default_fixed_alpha if fixed_alpha else None)
    if f2 is None or f3 is None:
        raise ValueError("v2_t_function and v3_t_function are required for this type")

    gas = op_point.gas
    pr = _Props(gas)
    R = pr.R

    # meanline result the spanwise solution is tied to
    if result is None:
        result = stage_eval_pressure_loss(stage, op_point, impulse=impulse, ko_data=ko_data, mu=mu,
                                  iter_loss=iter_loss, tol=tol, max_iter=max_iter, relax=relax)
    else:
        ml = result
    st, ro = ml.stator_state, ml.rotor_state
    omega = ml.extras["omega"]
    mdot_ml = ml.mdot
    T02, P02 = st.T02, st.P02
    dP0_rel = ro.P02_rel - ro.P03_rel # constant rotor loss [Pa]
    alpha2 = op_point.alpha2_deg
    alpha3 = ro.alpha3

    # span grids
    s, r_ = stage.stator, stage.rotor
    r_m2_mean = s.r_mean_2
    r_m3_mean = (r_.r_mean_3 if r_.r_mean_3 is not None
                 else r_.r_mean_2 if r_.r_mean_2 is not None else s.r_mean_2)
    hub2, tip2 = _span(s.r_hub_2, s.r_mean_2, s.h)
    hub3, tip3 = r_m3_mean - 0.5 * r_.h, r_m3_mean + 0.5 * r_.h
    r2 = np.linspace(hub2, tip2, num_stations)
    r3 = np.linspace(hub3, tip3, num_stations)
    if num_stations % 2 == 0: # same as the MATLAB version
        mid = num_stations // 2 - 1
        r2[mid] = 0.5 * (hub2 + tip2)
        r3[mid] = 0.5 * (hub3 + tip3)
    A2, A3 = _annulus_areas(r2), _annulus_areas(r3)
    u2, u3 = omega * r2, omega * r3

    # station 2: stator exit / rotor inlet
    def state2(C):
        v2t, v2a = _vt_va(f2, fixed_alpha, r2, C, st.V2 * np.cos(np.radians(alpha2)), alpha2)
        v2 = np.hypot(v2a, v2t)
        T2, P2 = _static_from_total(pr, T02, P02, v2)
        g2, cp2 = pr.gamma(T2, P2), pr.cp(T2, P2)
        w2t = v2t - u2
        w2 = np.hypot(v2a, w2t)
        T02_rel, P02_rel, h02_rel = _total_from_static(pr, T2, P2, w2)
        rho2 = P2 / (R * T2)
        mdist = rho2 * v2a * A2
        return dict(r=r2, v_t=v2t, v_a=v2a, v=v2, w=w2, u=u2,
                    alpha=np.degrees(np.arctan2(v2t, v2a)),
                    beta=np.degrees(np.arctan2(w2t, v2a)),
                    T=T2, P=P2, T0=np.full_like(r2, T02), P0=np.full_like(r2, P02),
                    T0_rel=T02_rel, P0_rel=P02_rel, h0_rel=h02_rel,
                    gamma=g2, cp=cp2, rho=rho2,
                    M=v2 / np.sqrt(g2 * R * T2), M_rel=w2 / np.sqrt(g2 * R * T2),
                    m_dot_dist=mdist, m_dot=mdist.sum())

    C2_0 = 0.5 * (st.V2 * np.cos(np.radians(alpha2))) ** 2
    C2 = _fzero(lambda C: state2(C)["m_dot"] - mdot_ml, C2_0)
    s2 = state2(C2)

    # station 3: rotor exit
    def state3(C):
        v3t, v3a = _vt_va(f3, fixed_alpha, r3, C, ro.v3 * np.cos(np.radians(alpha3)), alpha3)
        v3 = np.hypot(v3a, v3t)
        w3t = v3t - u3 
        w3 = np.hypot(v3a, w3t)
        P03_rel = s2["P0_rel"] - dP0_rel # constant (meanline) loss
        h03_rel = s2["h0_rel"] + 0.5 * (u3**2 - u2**2) # rothalpy along each streamline
        T03_rel = _T_from_h(pr, h03_rel, P03_rel, s2["T0_rel"])
        T3, P3 = _static_from_total(pr, T03_rel, P03_rel, w3)
        g3, cp3 = pr.gamma(T3, P3), pr.cp(T3, P3)
        T03, P03 = _total_from_static(pr, T3, P3, v3)[:2]
        rho3 = P3 / (R * T3)
        mdist = rho3 * v3a * A3
        return dict(r=r3, v_t=v3t, v_a=v3a, v=v3, w=w3, u=u3,
                    alpha=np.degrees(np.arctan2(v3t, v3a)),
                    beta=np.degrees(np.arctan2(w3t, v3a)),
                    T=T3, P=P3, T0=T03, P0=P03, T0_rel=T03_rel, P0_rel=P03_rel,
                    gamma=g3, cp=cp3, rho=rho3,
                    M=v3 / np.sqrt(g3 * R * T3), M_rel=w3 / np.sqrt(g3 * R * T3),
                    m_dot_dist=mdist, m_dot=mdist.sum())

    C3_0 = 0.5 * (ro.v3 * np.cos(np.radians(alpha3))) ** 2
    C3 = _fzero(lambda C: state3(C)["m_dot"] - s2["m_dot"], C3_0)
    s3 = state3(C3)

    # derived quantities
    g_m = 0.5 * (s2["gamma"] + s3["gamma"])
    kap = (g_m - 1.0) / g_m
    P01 = stage.P01
    deg_reaction = 1.0 - (1.0 - (s2["P"] / P01) ** kap) / (1.0 - (s3["P"] / P01) ** kap)
    delta_h0 = (u2 * s2["v_t"] - u3 * s3["v_t"]) / 1000.0 # [kJ/kg]

    def _isre_res(v_a, v_t, r):
        return np.gradient(v_a, r) * v_a + v_t / r * np.gradient(v_t * r, r)

    n = num_stations
    mid_idx = n // 2 - 1 if n % 2 == 0 else n // 2
    res = RadialEquilibriumResult(
        meanline=ml, st2=s2, st3=s3,
        m_dot=s2["m_dot"], m_dot_residual=s2["m_dot"] - s3["m_dot"],
        deg_reaction=deg_reaction, delta_h0=delta_h0,
        isre_2=_isre_res(s2["v_a"], s2["v_t"], r2),
        isre_3=_isre_res(s3["v_a"], s3["v_t"], r3),
        isre_const_2=C2, isre_const_3=C3, idx=(0, mid_idx, n - 1),
    )
    if plot:
        plot_radial_equilibrium(res)
    return res


"""
output
"""
def radial_table(res: RadialEquilibriumResult) -> pd.DataFrame:
    """Hub / mid / tip summary (pressures in bar like the MATLAB table)."""
    s2, s3, i = res.st2, res.st3, list(res.idx)
    rows = {
        "Radius 2 (m)": s2["r"][i], "Radius 3 (m)": s3["r"][i],
        "Alpha2 (deg)": s2["alpha"][i], "Beta2 (deg)": s2["beta"][i],
        "Alpha3 (deg)": s3["alpha"][i], "Beta3 (deg)": s3["beta"][i],
        "V2 (m/s)": s2["v"][i], "V3 (m/s)": s3["v"][i],
        "W2 (m/s)": s2["w"][i], "W3 (m/s)": s3["w"][i],
        "U2 (m/s)": s2["u"][i], "U3 (m/s)": s3["u"][i],
        "Density2 (kg/m^3)": s2["rho"][i], "Density3 (kg/m^3)": s3["rho"][i],
        "T2 (K)": s2["T"][i], "T3 (K)": s3["T"][i],
        "P2 (Bar)": s2["P"][i] / 1e5, "P3 (Bar)": s3["P"][i] / 1e5,
        "Mach2": s2["M"][i], "Mach3": s3["M"][i],
        "Mach2_rel": s2["M_rel"][i], "Mach3_rel": s3["M_rel"][i],
        "TotalMassFlow2 (kg/s)": np.full(3, s2["m_dot"]),
        "TotalMassFlow3 (kg/s)": np.full(3, s3["m_dot"]),
        "Degree of Reaction": res.deg_reaction[i], "DeltaH (kJ/kg)": res.delta_h0[i],
    }
    return pd.DataFrame(rows, index=["Hub", "Mid", "Tip"]).T


def plot_radial_equilibrium(res: RadialEquilibriumResult, show=True):
    s2, s3 = res.st2, res.st3
    r2, r3 = s2["r"], s3["r"]

    colors = {"s2": "blue", "s3": "red"}

    # Figure 1
    fig1 = make_subplots(
        rows=2, cols=2,
        subplot_titles=[
            "Pressure Distribution", "Velocity Distribution",
            "Flow Angle Distribution", "Stage Enthalpy Change Distribution"
        ]
    )

    def add_line(fig, x, y, name, color, row, col, dash="solid"):
        fig.add_trace(go.Scatter(
            x=x, y=y, mode="lines", name=name,
            line=dict(color=color, dash=dash)
        ), row=row, col=col)

    # Pressure
    add_line(fig1, r2, s2["P"] / 1e5, "P_2", "blue", 1, 1)
    add_line(fig1, r3, s3["P"] / 1e5, "P_3", "red", 1, 1)

    # Velocity
    add_line(fig1, r2, s2["v"], "V_2", "blue", 1, 2)
    add_line(fig1, r3, s3["v"], "V_3", "red", 1, 2)
    add_line(fig1, r2, s2["v_t"], "V_2t", "blue", 1, 2, "dash")
    add_line(fig1, r3, s3["v_t"], "V_3t", "red", 1, 2, "dash")

    # Flow angles
    add_line(fig1, r2, s2["alpha"], "alpha_2", "blue", 2, 1)
    add_line(fig1, r3, s3["alpha"], "alpha_3", "red", 2, 1)
    add_line(fig1, r2, s2["beta"], "beta_2", "blue", 2, 1, "dash")
    add_line(fig1, r3, s3["beta"], "beta_3", "red", 2, 1, "dash")

    # Enthalpy change
    add_line(fig1, r3, res.delta_h0, "Delta h0", "black", 2, 2)

    fig1.update_xaxes(title_text="Radius [m]", showgrid=True)
    fig1.update_yaxes(showgrid=True)

    fig1.update_yaxes(title_text="Pressure [bar]", row=1, col=1)
    fig1.update_yaxes(title_text="Velocity [m/s]", row=1, col=2)
    fig1.update_yaxes(title_text="Flow Angle [deg]", row=2, col=1)
    fig1.update_yaxes(title_text="Delta h0 [kJ/kg]", row=2, col=2)

    fig1.update_layout(
        title="Stage Radial Distributions",
        height=800, width=1100,
        template="plotly_white",
        legend=dict(groupclick="toggleitem")
    )

    # Figure 2
    fig2 = make_subplots(
        rows=2, cols=2,
        specs=[
            [{}, {}],
            [{}, {"secondary_y": True}]
        ],
        subplot_titles=[
            "Axial Velocity Distribution", "Mass Flow Distribution",
            "ISRE Residual Distribution", "Static Temperature and Density Distribution"
        ]
    )

    # Axial velocity
    add_line(fig2, r2, s2["v_a"], "V_2a", "blue", 1, 1)
    add_line(fig2, r3, s3["v_a"], "V_3a", "red", 1, 1)

    # Mass flow
    add_line(fig2, r2, s2["m_dot_dist"], "mdot_2", "black", 1, 2)
    add_line(fig2, r3, s3["m_dot_dist"], "mdot_3", "black", 1, 2, "dash")

    # ISRE residual
    add_line(fig2, r2, res.isre_2, "ISRE_2", "blue", 2, 1)
    add_line(fig2, r3, res.isre_3, "ISRE_3", "red", 2, 1)

    # Temperature
    add_line(fig2, r2, s2["T"], "T_2", "blue", 2, 2)
    add_line(fig2, r3, s3["T"], "T_3", "red", 2, 2)

    # Density (secondary y-axis)
    fig2.add_trace(go.Scatter(
        x=r2, y=s2["rho"], mode="lines", name="rho_2",
        line=dict(color="blue", dash="dash")
    ), row=2, col=2, secondary_y=True)

    fig2.add_trace(go.Scatter(
        x=r3, y=s3["rho"], mode="lines", name="rho_3",
        line=dict(color="red", dash="dash")
    ), row=2, col=2, secondary_y=True)

    fig2.update_xaxes(title_text="Radius [m]", showgrid=True)
    fig2.update_yaxes(showgrid=True)

    fig2.update_yaxes(title_text="Axial Velocity [m/s]", row=1, col=1)
    fig2.update_yaxes(title_text="Mass Flow [kg/s]", row=1, col=2)
    fig2.update_yaxes(title_text="ISRE Residual [m/s^2]", row=2, col=1)
    fig2.update_yaxes(title_text="Static Temperature [K]", row=2, col=2, secondary_y=False)
    fig2.update_yaxes(title_text="Density [kg/m^3]", row=2, col=2, secondary_y=True)

    fig2.update_layout(
        title="Stage Radial Distributions (Additional Properties)",
        height=800, width=1100,
        template="plotly_white",
        legend=dict(groupclick="toggleitem")
    )

    if show:
        fig1.show()
        fig2.show()

    return fig1, fig2

def plot_velocity_triangles_at_station(res: RadialEquilibriumResult, idx: int, name: str=None, show=True):
    s2, s3 = res.st2, res.st3
    r2, r3 = s2["r"], s3["r"]
    u2, u3 = s2["u"][idx], s3["u"][idx]
    v2a, v3a = s2["v_a"][idx], s3["v_a"][idx]
    v2t, v3t = s2["v_t"][idx], s3["v_t"][idx]
    w2a, w3a = v2a, v3a
    w2t, w3t = v2t - u2, v3t - u3
    v2 = s2["v"][idx]
    v3 = s3["v"][idx]
    w2 = s2["w"][idx]
    w3 = s3["w"][idx]

    if name is None:
        name = f"Velocity Triangles at Station {idx} (r={r2[idx]:.3f} m)"

    fig = plot_velocity_triangles(
        v1=v2, v2=v3, u=u2, w1=w2, w2=w3, chord_length=1.0,
        beta1=np.radians(s2["beta"][idx]), beta2=np.radians(s3["beta"][idx]),
        alpha1=np.radians(s2["alpha"][idx]), alpha2=np.radians(s3["alpha"][idx]),
        u2=u3,
        title_str=name,
        is_rotor=True
    )

    if show:
        fig.show()

    return fig