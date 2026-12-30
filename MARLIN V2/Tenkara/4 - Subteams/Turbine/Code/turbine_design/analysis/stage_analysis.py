"""
Stage evaluation and loss convergence.

Author: Amanjyoti Mridha

Conventions
-----------
* Angles are in degrees at the public API boundary, radians internally.
* Station numbering: 1 = stator inlet, 2 = stator exit / rotor inlet,
  3 = rotor exit.  "0" denotes a stagnation quantity.
* Y_N = (P01 - P02) / (P02 - P2)          (stator profile loss coefficient)
  Y_R = (P02rel - P03rel) / (P03rel - P3) (rotor profile loss coefficient)
"""
from __future__ import annotations

import math
import warnings
from collections.abc import Callable, Mapping
from dataclasses import dataclass, replace
from typing import Any, Final, Generic, Literal, TypeVar

from ..classes.BladeGeometry import BladeGeometry
from ..classes.Rotor import Rotor, Rotor_Thermodynamic_State
from ..classes.Stage import OperatingPoint, Stage, StageResult
from ..classes.Stator import Stator, Stator_Thermodynamic_State
from ..gas import gas_dynamics as gd
from ..gas import isentropic_relations as ir
from ..helpers import _avg
from .kacker_okapuu import nasa_kacker_okapuu_loss, KOLoss

__all__ = [
    "GasState",
    "KOLoss",
    "LossIteration",
    "RotorKinematics",
    "StatorKinematics",
    "compute_row_loss",
    "stage_eval_pressure_loss",
]

"""
Constants and type aliases
"""

_PROP_TOL: Final[float] = 1e-9
_PROP_MAX_ITER: Final[int] = 50

RowKind = Literal["stator", "rotor"]

#: ``(iteration, Y, Y_calc, error)`` for the profile-loss loop,
#: ``(iteration, Y_R, Y_tc, eta_tt, eta_tt_target, error)`` for the tip loop.
HistoryEntry = tuple[float, ...]

_S = TypeVar("_S")
_K = TypeVar("_K")


"""
Gas helpers
"""


@dataclass(frozen=True, slots=True)
class GasState:
    """Gas properties evaluated at a single (T, P) point."""

    gamma: float
    R: float
    cp: float

    @property
    def kappa(self) -> float:
        """Isentropic exponent ``(gamma - 1) / gamma``."""
        return (self.gamma - 1.0) / self.gamma

    def speed_of_sound(self, T: float) -> float:
        return math.sqrt(self.gamma * self.R * T)

    def mach(self, V: float, T: float) -> float:
        a = self.speed_of_sound(T)
        return V / a if a > 0.0 else float("nan")

    def density(self, T: float, P: float) -> float:
        return P / (self.R * T)


def _gas_state(gas: gd.Gas, T: float, P: float) -> GasState:
    """Bundle (gamma, R, cp) from the gas model at a static state."""
    return GasState(
        gamma=float(gas.get_gamma(T, P)),
        R=float(gas.get_specific_gas_constant()),
        cp=float(gas.get_specific_heat(T, P)),
    )


def _gas_viscosity(gas: gd.Gas, T: float, P: float) -> float:
    """Dynamic viscosity [Pa s] taken directly from the gas model."""
    return float(gas.get_dynamic_viscosity(T, P))


def _h0(gas: gd.Gas, T0: float, P0: float) -> float:
    """Stagnation enthalpy [J/kg] at a stagnation state."""
    return float(gas.get_enthalpy(T0, P0))


def _stagnation_pressure(gamma: float, P: float, T0: float, T: float) -> float:
    """Stagnation pressure from a static state via the isentropic relation."""
    result = ir.calc_pres_temp(gamma, P=P, T0=T0, T=T)
    if isinstance(result, Mapping):
        return float(result["P0"])
    return float(result.P0)  # type: ignore[union-attr]


def _mean_kappa(gas: gd.Gas, T01: float, P01: float, T03: float, P03: float) -> float:
    """Mean isentropic exponent between station 01 and station 03."""
    g = 0.5 * (float(gas.get_gamma(T01, P01)) + float(gas.get_gamma(T03, P03)))
    return (g - 1.0) / g


def _solve_static_temperature(
    T0: float, P: float, P0: float, gas: gd.Gas
) -> tuple[float, GasState]:
    """
    Fixed-point solve for the static temperature ``T`` satisfying
    ``T0 = T * (P0 / P) ** gamma(T, P) / (gamma(T, P) - 1)``.

    Returns ``(T, gas_state_at_T)``.
    """
    T = T0
    gs = _gas_state(gas, T, P)
    for _ in range(_PROP_MAX_ITER):
        T_new = T0 * (P / P0) ** gs.kappa
        converged = abs(T_new - T) < _PROP_TOL
        T = T_new
        gs = _gas_state(gas, T, P)
        if converged:
            return T, gs

    warnings.warn(
        "static temperature fixed point did not converge "
        f"within {_PROP_MAX_ITER} iterations",
        RuntimeWarning,
        stacklevel=2,
    )
    return T, gs


def _carry(prev: object | None, name: str, default: float) -> float:
    """Carry a value forward from a previous design state, else use ``default``."""
    if prev is None:
        return float(default)
    value = getattr(prev, name, None)
    return float(default) if value is None else float(value)

"""
Row geometry / station extraction
"""


@dataclass(frozen=True, slots=True)
class RowStations:
    """Conditions and metal angles seen by one blade row."""

    M_in: float
    M_out: float
    P_in: float
    P_out: float
    P_static_out: float
    V_out: float
    T_out: float
    alpha_in_deg: float
    alpha_out_deg: float
    metal_in_deg: float
    metal_out_deg: float
    gas: GasState


def _stator_stations(state: Stator_Thermodynamic_State, blisk: Stator) -> RowStations:
    return RowStations(
        M_in=state.M1,
        M_out=state.M2,
        P_in=state.P1,
        P_out=state.P2,
        P_static_out=state.P2,
        V_out=state.v2,
        T_out=state.T2,
        alpha_in_deg=state.alpha1,
        alpha_out_deg=state.alpha2,
        metal_in_deg=blisk.alpha1_metal,
        metal_out_deg=blisk.alpha2_metal,
        gas=GasState(state.gamma2, state.R2, state.cp2),
    )


def _rotor_stations(state: Rotor_Thermodynamic_State, blisk: Rotor) -> RowStations:
    return RowStations(
        M_in=state.M2_rel,
        M_out=state.M3_rel,
        P_in=state.P2,
        P_out=state.P3,
        P_static_out=state.P3,
        V_out=state.w3,
        T_out=state.T3,
        alpha_in_deg=state.beta2,
        alpha_out_deg=state.beta3,
        metal_in_deg=blisk.beta2_metal,
        metal_out_deg=blisk.beta3_metal,
        gas=GasState(state.gamma3, state.R3, state.cp3),
    )


def _row_radii(blisk: Stator | Rotor) -> tuple[float, float, float]:
    """``(hub, mean, tip)`` mean radii [m] for the row."""
    if isinstance(blisk, Stator):
        return (
            _avg(blisk.rhub1, blisk.rhub2),
            _avg(blisk.rmean1, blisk.rmean2),
            _avg(blisk.r1, blisk.r2),
        )
    return (
        _avg(blisk.rhub2, blisk.rhub3),
        _avg(blisk.rmean2, blisk.rmean3),
        _avg(blisk.r2, blisk.r3),
    )


def _stator_row(
    stage: Stage, state: Stator_Thermodynamic_State | Rotor_Thermodynamic_State
) -> tuple[Stator, RowStations]:
    if not isinstance(state, Stator_Thermodynamic_State):
        raise TypeError(
            f"stator row requires Stator_Thermodynamic_State, "
            f"got {type(state).__name__}"
        )
    return stage.stator, _stator_stations(state, stage.stator)


def _rotor_row(
    stage: Stage, state: Stator_Thermodynamic_State | Rotor_Thermodynamic_State
) -> tuple[Rotor, RowStations]:
    if not isinstance(state, Rotor_Thermodynamic_State):
        raise TypeError(
            f"rotor row requires Rotor_Thermodynamic_State, "
            f"got {type(state).__name__}"
        )
    return stage.rotor, _rotor_stations(state, stage.rotor)


"""
Row loss
"""


def compute_row_loss(
    stage: Stage,
    state: Stator_Thermodynamic_State | Rotor_Thermodynamic_State,
    row: RowKind,
    gas: gd.Gas,
    *,
    ko_data: Mapping[str, Any] | None = None,
    mu: float | None = None,
    use_CFM: bool = True,
) -> KOLoss:
    """
    K&O profile loss for one blade row.

    Parameters
    ----------
    gas:
        Gas model used to obtain the dynamic viscosity when ``mu`` is ``None``.
    mu:
        Dynamic viscosity [Pa s].  When ``None`` it is evaluated from ``gas``
        at the row **exit** static state, which is the state used for the
        Reynolds number.
    """
    if row == "stator":
        blisk, st = _stator_row(stage, state)
    elif row == "rotor":
        blisk, st = _rotor_row(stage, state)
    else:  # pragma: no cover - guarded by RowKind
        raise ValueError(f"row must be 'stator' or 'rotor', got {row!r}")

    bg: BladeGeometry | None = blisk.meanline_blade_geometry
    if bg is None:
        raise ValueError(f"{row}: meanline_blade_geometry is not set")

    c = float(blisk.c)
    h = float(blisk.h)
    pitch = float(blisk.pitch)
    bx = float(bg.bx)
    for name, value in (("c", c), ("h", h), ("pitch", pitch), ("bx", bx)):
        if not math.isfinite(value) or value <= 0.0:
            raise ValueError(f"{row}: {name} must be positive, got {value}")

    rhub_mean, rmean_mean, rtip_mean = _row_radii(blisk)
    if rmean_mean <= 0.0 or rtip_mean <= 0.0:
        raise ValueError(f"{row}: invalid mean radii (rmean={rmean_mean}, rtip={rtip_mean})")
    rH_rT = rhub_mean / rtip_mean
    rT_rm = rtip_mean / rmean_mean

    throat_opening = float(bg.A_t) / h
    if throat_opening <= 0.0:
        raise ValueError(f"{row}: blade throat area A_t must be positive")

    t_max_raw = bg.get_max_thickness()
    t_max = 0.0 if t_max_raw is None else float(t_max_raw)

    sp: Mapping[str, Any] = blisk.sub_params or {}
    tip_clearance = float(sp.get("tip_clearance", 0.0)) * h if row == "rotor" else 0.0
    shrouded = bool(sp.get("shrouded", False)) if row == "rotor" else False

    if mu is None:
        mu = _gas_viscosity(gas, st.T_out, st.P_static_out)
    if not math.isfinite(mu) or mu <= 0.0:
        raise ValueError(f"{row}: dynamic viscosity must be positive, got {mu}")

    rho_out = st.P_static_out / (st.gas.R * st.T_out)
    Re = rho_out * st.V_out * c / mu

    return nasa_kacker_okapuu_loss(
        ko_data=ko_data,
        Re=Re,
        M_in=st.M_in,
        M_out=st.M_out,
        P_in=st.P_in,
        P_out=st.P_out,
        gamma=st.gas.gamma,
        rH_rT=rH_rT,
        row=row,
        alpha_in_deg=st.alpha_in_deg,
        alpha_out_deg=st.alpha_out_deg,
        beta_in_deg=st.metal_in_deg,
        beta_out_deg=st.metal_out_deg,
        chord=c,
        axial_chord=bx,
        height=h,
        pitch=pitch,
        te_thickness=float(bg.te_thickness),
        A_t=throat_opening,
        t_max=t_max,
        k=tip_clearance,
        shrouded=shrouded,
        tip_clearance=tip_clearance,
        rT_rm=rT_rm,
        use_CFM=use_CFM,
    )


"""
Row kinematics containers
"""


@dataclass(frozen=True, slots=True)
class StatorKinematics:
    rho2: float
    A2: float
    zeta_N: float
    mdot2: float


@dataclass(frozen=True, slots=True)
class RotorKinematics:
    omega: float
    rho3: float
    A3: float
    zeta_R: float
    delta_eta_tc_eta0: float = 0.0
    Y_tc: float = 0.0


"""
Stator evaluation (station 1 -> 2)
"""


def _stator_eval(
    stage: Stage,
    op: OperatingPoint,
    Y_N: float,
    *,
    use_cooling: bool = False,
) -> tuple[Stator_Thermodynamic_State, StatorKinematics]:
    """
    Evaluate the stator for a given profile loss coefficient ``Y_N``.

    ``use_cooling`` is accepted for API symmetry with the rotor and is
    currently a no-op for the stator.
    """
    st = stage.stator
    gas = op.gas
    T01, P01, P2 = op.T01, op.P01, op.P2

    if not (0.0 < P2 < P01):
        raise ValueError(f"stator: need 0 < P2 < P01, got P2={P2}, P01={P01}")
    if not math.isfinite(Y_N) or Y_N < 0.0:
        raise ValueError(f"stator: Y_N must be non-negative, got {Y_N}")

    gs1 = _gas_state(gas, T01, P01)

    # Y_N = (P01 - P02) / (P02 - P2)  ->  P02 = (P01 + Y_N * P2) / (1 + Y_N)
    P02 = (P01 + Y_N * P2) / (1.0 + Y_N)
    T02 = T01  # adiabatic row

    # Station 2 static temperature: fixed point, since gas properties depend on T2.
    T2, gs2 = _solve_static_temperature(T02, P2, P02, gas)

    V2 = math.sqrt(max(2.0 * gs2.cp * (T02 - T2), 0.0))
    T2s = T01 * (P2 / P01) ** gs1.kappa
    V2_is = math.sqrt(max(2.0 * gs1.cp * (T01 - T2s), 0.0))

    dyn_head = 0.5 * V2**2 / gs2.cp
    zeta_N = (T2 - T2s) / dyn_head if dyn_head > 0.0 else 0.0

    M2 = gs2.mach(V2, T2)
    rho2 = gs2.density(T2, P2)

    A2 = float(st.area2)  # <-- area taken straight from the Stator class
    if A2 <= 0.0:
        raise ValueError(f"stator: area2 must be positive, got {A2}")

    a2 = math.radians(op.alpha2)
    Vx2 = V2 * math.cos(a2)
    mdot2 = rho2 * Vx2 * A2

    prev = st.design_state
    mdot1 = float(op.mdot)
    eta = (T01 - T2) / (T01 - T2s) if T01 != T2s else float("nan")

    state = Stator_Thermodynamic_State(
        gamma1=gs1.gamma, R1=gs1.R, cp1=gs1.cp,
        gamma2=gs2.gamma, R2=gs2.R, cp2=gs2.cp,
        v1=_carry(prev, "v1", 0.0),
        v2=V2,
        v2_is=V2_is,
        alpha1=_carry(prev, "alpha1", 0.0),
        alpha2=op.alpha2,
        M1=_carry(prev, "M1", 0.0),
        M2=M2,
        P1=_carry(prev, "P1", P01),
        P01=P01,
        T1=_carry(prev, "T1", T01),
        T01=T01,
        P2=P2,
        P2_is=P2,
        P02=P02,
        P02_is=P01,
        T2=T2,
        T2_is=T2s,
        T02=T02,
        T02_is=T01,
        mdot1=mdot1,
        mdot2=mdot2,
        mdot_diff=mdot1 - mdot2,
        efficiency=eta,
        y_loss=Y_N,
    )
    return state, StatorKinematics(rho2=rho2, A2=A2, zeta_N=zeta_N, mdot2=mdot2)


"""
Rotor evaluation (station 2 -> 3)
"""


def _rotor_eval(
    stage: Stage,
    op: OperatingPoint,
    st_state: Stator_Thermodynamic_State,
    st_kin: StatorKinematics,
    Y_R: float,
    *,
    impulse: bool = False,
    use_cooling: bool = False,
) -> tuple[Rotor_Thermodynamic_State, RotorKinematics]:
    """
    Evaluate the rotor for a given profile loss coefficient ``Y_R``.

    Rothalpy is conserved; ``efficiency`` / ``power_*`` are filled in later by
    :func:`stage_eval_pressure_loss`.
    """
    ro = stage.rotor
    gas = op.gas
    P3 = op.P3
    omega = 2.0 * math.pi * op.rpm / 60.0

    if not (0.0 < P3 <= st_state.P2):
        raise ValueError(f"rotor: need 0 < P3 <= P2, got P3={P3}, P2={st_state.P2}")
    if not math.isfinite(Y_R) or Y_R < 0.0:
        raise ValueError(f"rotor: Y_R must be non-negative, got {Y_R}")

    V2, T2, P2 = st_state.v2, st_state.T2, st_state.P2
    P02, T02, M2 = st_state.P02, st_state.T02, st_state.M2
    Vx2, Vt2 = st_state.vx2(), st_state.vt2()
    g2, R2, cp2 = st_state.gamma2, st_state.R2, st_state.cp2

    # Mean radii: prefer the rotor's own, fall back to the stator's.
    r2 = float(ro.rmean2) if ro.rmean2 else float(stage.stator.rmean2)
    r3 = float(ro.rmean3) if ro.rmean3 else r2
    U2, U3 = omega * r2, omega * r3

    # rotor inlet, relative frame 
    Wt2 = Vt2 - U2
    W2 = math.hypot(Vx2, Wt2)
    beta2 = math.degrees(math.atan2(Wt2, Vx2))
    M2_rel = W2 / math.sqrt(g2 * R2 * T2)
    T02_rel = T2 + W2**2 / (2.0 * cp2)
    P02_rel = _stagnation_pressure(g2, P2, T02_rel, T2)

    # rotor exit (station 3) 
    # Y_R = (P02rel - P03rel) / (P03rel - P3)
    T3 = T2
    T3_is = T2
    T03_rel = T03_rel_is = T02_rel
    P03_rel = P03_rel_is = P3
    W3_is = 0.0

    for _ in range(_PROP_MAX_ITER):
        gs3 = _gas_state(gas, T3, P3)
        kap = gs3.kappa
        ex = gs3.gamma / (gs3.gamma - 1.0)

        T3_is = T2 * (P3 / P2) ** kap
        T03_rel_is = T02_rel + (U3**2 - U2**2) / (2.0 * gs3.cp)
        W3_is = math.sqrt(max(2.0 * gs3.cp * (T03_rel_is - T3_is), 0.0))
        P03_rel_is = P3 * (T03_rel_is / T3_is) ** ex
        P03_rel = (P03_rel_is + Y_R * P3) / (1.0 + Y_R)
        T03_rel = T03_rel_is
        T3_new = T03_rel * (P3 / P03_rel) ** kap

        done = abs(T3_new - T3) < _PROP_TOL
        T3 = T3_new
        if done:
            break
    else:
        warnings.warn(
            "rotor exit temperature fixed point did not converge "
            f"within {_PROP_MAX_ITER} iterations",
            RuntimeWarning,
            stacklevel=2,
        )

    gs3 = _gas_state(gas, T3, P3)
    W3 = math.sqrt(max(2.0 * gs3.cp * (T03_rel - T3), 0.0))
    M3_rel = gs3.mach(W3, T3)
    dyn_head3 = 0.5 * W3**2 / gs3.cp
    zeta_R = (T3 - T3_is) / dyn_head3 if dyn_head3 > 0.0 else 0.0

    b3 = math.radians(-beta2) if impulse else math.radians(op.beta3)
    Wx3 = W3 * math.cos(b3)
    Wt3 = W3 * math.sin(b3)
    Vt3 = Wt3 + U3
    V3 = math.hypot(Wx3, Vt3)
    alpha3 = math.degrees(math.atan2(Vt3, Wx3))
    T03 = T3 + V3**2 / (2.0 * gs3.cp)
    P03 = _stagnation_pressure(gs3.gamma, P3, T03, T3)
    M3 = gs3.mach(V3, T3)
    rho3 = gs3.density(T3, P3)

    A3 = float(ro.area3)  # <-- area taken straight from the Rotor class
    if A3 <= 0.0:
        raise ValueError(f"rotor: area3 must be positive, got {A3}")

    mdot3 = rho3 * Wx3 * A3
    mdot2 = st_state.mdot2
    mdot_diff = mdot2 - mdot3

    mdot_cooling = (
        float((ro.sub_params or {}).get("mdot_cooling", 0.0)) if use_cooling else 0.0
    )
    mdot_total = mdot2 + mdot_cooling
    mdot_cooling_fraction = mdot_cooling / mdot_total if mdot_total > 0.0 else 0.0

    state = Rotor_Thermodynamic_State(
        gamma2=g2, R2=R2, cp2=cp2,
        gamma3=gs3.gamma, R3=gs3.R, cp3=gs3.cp,
        P2=P2, P02=P02, T2=T2, T02=T02, v2=V2,
        T02_rel_is=T02_rel, P02_rel_is=P02_rel,
        T02_rel=T02_rel, P02_rel=P02_rel,
        w2=W2, u2=U2, M2=M2, M2_rel=M2_rel,
        alpha2=op.alpha2, beta2=beta2,
        T03_rel=T03_rel, T03_rel_is=T03_rel_is,
        T3=T3, T3_is=T3_is, T03=T03,
        P03=P03, P03_rel=P03_rel, P03_rel_is=P03_rel_is,
        P3=P3, P3_is=P3,
        v3=V3, u3=U3, w3=W3, w3_is=W3_is,
        alpha3=alpha3, beta3=math.degrees(b3),
        M3=M3, M3_rel=M3_rel,
        mdot2=mdot2, mdot3=mdot3, mdot_diff=mdot_diff,
        mdot_cooling=mdot_cooling,
        mdot_cooling_fraction=mdot_cooling_fraction,
        efficiency=0.0,        # set by stage_eval_pressure_loss
        y_loss=Y_R,
        power_ideal=0.0,       # set by stage_eval_pressure_loss
        power_actual=0.0,      # set by stage_eval_pressure_loss
        rpm=op.rpm,
    )
    kin = RotorKinematics(omega=omega, rho3=rho3, A3=A3, zeta_R=zeta_R)
    return state, kin


"""
Loss-coefficient fixed-point iteration
"""


@dataclass(frozen=True, slots=True)
class LossIteration(Generic[_S, _K]):
    """Result of a loss-coefficient fixed-point iteration."""

    state: _S
    kin: _K
    loss: KOLoss
    Y: float
    converged: bool
    history: list[HistoryEntry]


def _iterate_loss(
    eval_fn: Callable[[float], tuple[_S, _K]],
    loss_fn: Callable[[_S], KOLoss],
    Y0: float,
    *,
    tol: float = 1e-6,
    max_iter: int = 50,
    relax: float = 1.0,
) -> LossIteration[_S, _K]:
    """
    Fixed-point iteration on the profile loss coefficient ``Y``.

    ``eval_fn(Y)`` evaluates the row; ``loss_fn(state)`` returns the K&O loss
    whose ``Y`` becomes the next estimate.
    """
    Y = float(Y0)
    history: list[HistoryEntry] = []
    converged = False
    state: _S | None = None
    kin: _K | None = None
    loss: KOLoss | None = None

    for it in range(max_iter):
        state, kin = eval_fn(Y)
        loss = loss_fn(state)
        Y_calc = float(loss.Y)
        if not math.isfinite(Y_calc):
            raise ValueError(f"K&O loss returned non-finite Y at iteration {it}")

        err = abs(Y_calc - Y)
        history.append((float(it), Y, Y_calc, err))
        if err < tol:
            converged = True
            break
        Y = Y + relax * (Y_calc - Y)

    if state is None or kin is None or loss is None:
        raise RuntimeError("loss iteration produced no result (max_iter <= 0?)")

    return LossIteration(
        state=state, kin=kin, loss=loss, Y=Y, converged=converged, history=history
    )


def _iterate_loss_with_tip_clearance(
    stage: Stage,
    op: OperatingPoint,
    st_state: Stator_Thermodynamic_State,
    st_kin: StatorKinematics,
    *,
    impulse: bool,
    use_cooling: bool,
    ko_data: Mapping[str, Any] | None,
    mu: float | None,
    use_CFM: bool,
    Y_R0: float,
    tol: float,
    max_iter: int,
    relax: float,
) -> LossIteration[Rotor_Thermodynamic_State, RotorKinematics]:
    """
    Rotor profile-loss iteration, followed by a second iteration that folds in
    the tip-clearance loss so that the stage ``eta_tt`` matches the
    tip-clearance-corrected target.
    """
    gas = op.gas
    T01, P01 = op.T01, op.P01

    def rotor_eval(Y: float) -> tuple[Rotor_Thermodynamic_State, RotorKinematics]:
        return _rotor_eval(
            stage, op, st_state, st_kin, Y, impulse=impulse, use_cooling=use_cooling
        )

    def rotor_loss(state: Rotor_Thermodynamic_State) -> KOLoss:
        return compute_row_loss(
            stage, state, "rotor", gas, ko_data=ko_data, mu=mu, use_CFM=use_CFM
        )

    profile = _iterate_loss(
        rotor_eval, rotor_loss, Y_R0, tol=tol, max_iter=max_iter, relax=relax
    )

    r_state = profile.state
    r_kin = profile.kin
    ko_R = profile.loss
    Y_R = profile.Y
    ok_R = profile.converged
    hist_R: list[HistoryEntry] = list(profile.history)

    delta_eta_tc_eta0 = float(getattr(ko_R, "delta_eta_tip_eta_0", 0.0))
    if not (delta_eta_tc_eta0 > 0.0):
        return LossIteration(r_state, r_kin, ko_R, Y_R, ok_R, hist_R)

    # Target eta_tt with the tip-clearance penalty applied.
    h01 = _h0(gas, T01, P01)
    h03 = _h0(gas, r_state.T03, r_state.P03)
    kap = _mean_kappa(gas, T01, P01, r_state.T03, r_state.P03)
    T03_ss = T01 * (r_state.P03 / P01) ** kap
    eta_tt_0 = (h01 - h03) / (h01 - _h0(gas, T03_ss, r_state.P03))
    eta_tt_target = eta_tt_0 * (1.0 - delta_eta_tc_eta0)

    Y_tc = 0.01 * Y_R
    Y_R_total = Y_R + Y_tc

    for it in range(max_iter):
        ko_R = rotor_loss(r_state)
        if not math.isfinite(ko_R.Y):
            raise ValueError(
                f"K&O loss returned non-finite Y at tip-clearance iteration {it}"
            )
        Y_tc = Y_R_total - float(ko_R.Y)

        r_state, r_kin = rotor_eval(Y_R_total)
        h03 = _h0(gas, r_state.T03, r_state.P03)
        kap = _mean_kappa(gas, T01, P01, r_state.T03, r_state.P03)
        T03_ss = T01 * (r_state.P03 / P01) ** kap
        eta_tt = (h01 - h03) / (h01 - _h0(gas, T03_ss, r_state.P03))

        err = eta_tt - eta_tt_target
        hist_R.append((float(it), Y_R_total, Y_tc, eta_tt, eta_tt_target, err))
        if abs(err) < tol:
            ok_R = True
            break
        Y_R_total = Y_R_total + relax * err

    r_kin = replace(r_kin, delta_eta_tc_eta0=delta_eta_tc_eta0, Y_tc=Y_tc)
    return LossIteration(
        state=r_state, kin=r_kin, loss=ko_R, Y=Y_R_total, converged=ok_R, history=hist_R
    )


"""
Public entry point
"""


def stage_eval_pressure_loss(
    stage: Stage,
    op: OperatingPoint,
    impulse: bool = False,
    use_cooling: bool = False,
    ko_data: Mapping[str, Any] | None = None,
    mu: float | None = None,
    iter_loss: bool = True,
    tol: float = 1e-6,
    max_iter: int = 50,
    relax: float = 1.0,
    *,
    Y_N0: float | None = None,
    Y_R0: float | None = None,
    use_CFM: bool = True,
) -> StageResult:
    """
    Evaluate a turbine stage at one operating point with pressure-loss coupling.

    Parameters
    ----------
    stage:
        The stage (stator + rotor geometry).
    op:
        Operating point: ``T01``, ``P01``, ``P2``, ``P3``, ``rpm``, ``alpha2``,
        ``beta3``, ``mdot`` and the ``gas`` model.
    impulse:
        Use the impulse rotor-exit angle ``beta3 = -beta2`` instead of ``op.beta3``.
    use_cooling:
        Read ``rotor.sub_params['mdot_cooling']`` and report the cooling
        mass-flow fraction.
    ko_data:
        Data table forwarded to the K&O loss model.
    mu:
        Dynamic viscosity [Pa s].  If ``None`` it is taken from ``op.gas`` at
        each row's exit static state.
    iter_loss:
        Iterate the loss coefficients to convergence; otherwise use ``Y_N0``/``Y_R0``.
    Y_N0, Y_R0:
        Initial (or fixed) stator/rotor loss coefficients.  Defaults to 0.05.
    use_CFM:
        Forwarded to the K&O loss model.
    """
    gas = op.gas
    T01, P01, P2, P3 = op.T01, op.P01, op.P2, op.P3
    if not (P3 <= P2 < P01):
        raise ValueError(f"Need P3 <= P2 < P01, got P3={P3}, P2={P2}, P01={P01}")

    Y_N0 = 0.05 if Y_N0 is None else float(Y_N0)
    Y_R0 = 0.05 if Y_R0 is None else float(Y_R0)

    # stator 
    if iter_loss:
        st_iter = _iterate_loss(
            lambda Y: _stator_eval(stage, op, Y, use_cooling=use_cooling),
            lambda s: compute_row_loss(
                stage, s, "stator", gas, ko_data=ko_data, mu=mu, use_CFM=use_CFM
            ),
            Y_N0,
            tol=tol,
            max_iter=max_iter,
            relax=relax,
        )
        st_state: Stator_Thermodynamic_State = st_iter.state
        st_kin: StatorKinematics = st_iter.kin
        ko_N: KOLoss | None = st_iter.loss
        Y_N, ok_N, hist_N = st_iter.Y, st_iter.converged, st_iter.history
    else:
        st_state, st_kin = _stator_eval(stage, op, Y_N0, use_cooling=use_cooling)
        ko_N, Y_N, ok_N, hist_N = None, Y_N0, True, []

    stage.stator.design_state = st_state

    # rotor 
    if iter_loss:
        r_iter = _iterate_loss_with_tip_clearance(
            stage,
            op,
            st_state,
            st_kin,
            impulse=impulse,
            use_cooling=use_cooling,
            ko_data=ko_data,
            mu=mu,
            use_CFM=use_CFM,
            Y_R0=Y_R0,
            tol=tol,
            max_iter=max_iter,
            relax=relax,
        )
        r_state: Rotor_Thermodynamic_State = r_iter.state
        r_kin: RotorKinematics = r_iter.kin
        ko_R: KOLoss | None = r_iter.loss
        Y_R, ok_R, hist_R = r_iter.Y, r_iter.converged, r_iter.history
    else:
        r_state, r_kin = _rotor_eval(
            stage, op, st_state, st_kin, Y_R0, impulse=impulse, use_cooling=use_cooling
        )
        ko_R, Y_R, ok_R, hist_R = None, Y_R0, True, []

    # unpack 
    V2, T2 = st_state.v2, st_state.T2
    Vx2, Vt2 = st_state.vx2(), st_state.vt2()
    rho2, A2, zeta_N, mdot2 = st_kin.rho2, st_kin.A2, st_kin.zeta_N, st_kin.mdot2

    U2, U3, omega = r_state.u2, r_state.u3, r_kin.omega
    Wx3, Vt3 = r_state.wx3(), r_state.vt3()
    rho3, A3, zeta_R = r_kin.rho3, r_kin.A3, r_kin.zeta_R
    W3, T3, T03, P03 = r_state.w3, r_state.T3, r_state.T03, r_state.P03
    mdot3 = r_state.mdot3

    # stage-level gas properties (mean of 01 and 03) 
    gs01 = _gas_state(gas, T01, P01)
    gs03 = _gas_state(gas, T03, P03)
    g = 0.5 * (gs01.gamma + gs03.gamma)
    R = float(gas.get_specific_gas_constant())
    cp = 0.5 * (gs01.cp + gs03.cp)
    kap = (g - 1.0) / g

    # work 
    h01 = _h0(gas, T01, P01)
    h03 = _h0(gas, T03, P03)
    work = h01 - h03
    work_euler = U2 * Vt2 - U3 * Vt3
    mdot = mdot2
    power = mdot * work
    torque = power / omega if omega != 0.0 else float("nan")

    # efficiencies 
    loss = 0.5 * V2**2 * zeta_N + 0.5 * W3**2 * zeta_R * (T3 / T2)
    eta_tt = 1.0 / (1.0 + loss / work) if work != 0.0 else float("nan")

    T03_ss = T01 * (P03 / P01) ** kap
    eta_tt_direct = (h01 - h03) / (h01 - _h0(gas, T03_ss, P03))

    T3_ss = T01 * (P3 / P01) ** kap
    eta_ts = (h01 - h03) / (h01 - _h0(gas, T3_ss, P3))

    # dynamic-head-based loss coefficients 
    Yp_R = (r_state.P02_rel - r_state.P03_rel) / (0.5 * rho3 * W3**2)
    Yp_N = (P01 - st_state.P02) / (0.5 * rho2 * V2**2)

    # finish rotor state 
    r_state.efficiency = eta_tt
    r_state.power_ideal = power / eta_tt if eta_tt else float("nan")
    r_state.power_actual = power
    stage.rotor.design_state = r_state

    return StageResult(
        stator_state=st_state,
        rotor_state=r_state,
        zeta_N=zeta_N,
        zeta_R=zeta_R,
        Yp_N=Yp_N,
        Yp_R=Yp_R,
        eta_tt=eta_tt,
        eta_tt_direct=eta_tt_direct,
        eta_ts=eta_ts,
        work=work,
        work_euler=work_euler,
        power=power,
        torque=torque,
        T03=T03,
        P03=P03,
        P3ss=P3,
        T3ss=T3_ss,
        mdot=mdot,
        mdot_diff=r_state.mdot_diff,
        converged=bool(ok_N and ok_R),
        extras=dict(
            U2=U2,
            U3=U3,
            Vx2=Vx2,
            Vx3=Wx3,
            Vt2=Vt2,
            Vt3=Vt3,
            omega=omega,
            rho2=rho2,
            rho3=rho3,
            A2=A2,
            A3=A3,
            cp=cp,
            gamma=g,
            R=R,
            mu=mu,
            Y_N=Y_N,
            Y_R=Y_R,
            Y_tc=r_kin.Y_tc,
            delta_eta_tc_eta0=r_kin.delta_eta_tc_eta0,
            ko_N=ko_N,
            ko_R=ko_R,
            converged_N=ok_N,
            converged_R=ok_R,
            loss_history_N=hist_N,
            loss_history_R=hist_R,
        ),
    )