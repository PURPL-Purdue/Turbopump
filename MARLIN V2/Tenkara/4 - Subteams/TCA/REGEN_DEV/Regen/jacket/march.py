"""
Regen jacket march - Heister et al., Rocket Propulsion, 6.5.2. Forward problem:
given the channel geometry, find the wall and coolant temperatures and the
coolant pressure. At every station the heat leaving the gas equals the heat
through the wall equals the heat into the coolant (Eq. 6.29):

    q = h_g (T_r - T_wg) = k_w (T_wg - T_wl) / t_w = h_l (T_wl - T_l)

Procedure 6.5.2, step by step:
    1   system design, inflow, geometry      regen.yaml -> Jacket, build_case()
    2   N, m_dot_chan (Eq. 6.31)              the run script
    3   step to the next segment              march() loop
    4   guess T_wg                            brentq on residual()
    5   h_g (Bartz, Eq. 6.13), q = h_g (T_r - T_wg)          station_fluxes()
    6   T_wl from wall conduction                            station_fluxes()
    7   h_l (jk.hl, the regen.yaml correlation)              station_fluxes()
        times the fin factor phi if fins are on             coolant_area_factor()
    8   q = h_l phi (T_wl - T_l), compare with step 6        residual()
    9   iterate until they agree                             brentq
    10  T_l update (Eq. 6.39), p_l update (Eq. 6.36/6.37)    advance_coolant()
    11  next segment                                         march() loop

Only the book's equations are used, plus one optional extension: fin conduction
through the lands (jacket.fin_conduction, heat_transfer/fins.py, Blong 2024
Eqs. 21-27), which the book mentions but leaves out of the procedure. When fin_conduction is False, phi = 1
and the procedure is the book's. Not included: the momentum pressure loss from
coolant density change, film cooling, and combustion efficiency on the gas
temperature. Step 12 (structural check) is left to FEA.

Second option: jacket.conduction_2d replaces steps 6-8 (planar wall + fins) with
2D conduction in the channel cross-section (solve_station_2d()).

Indexing: every array is indexed by geometry station, i = 0 at the injector
face, i = m-1 at the nozzle exit. The march walks the stations in coolant order
(m-1 -> 0 for counterflow) and stores results at the geometry index.

Pure physics: no config reads. jacket/jacket_inputs.py builds the Jacket from regen.yaml.
"""
import math
from dataclasses import dataclass
from types import ModuleType
from typing import Callable

import numpy as np
from scipy.optimize import brentq

from engine.cea_interface import size_engine
from engine.contour import build_contour
from heat_transfer.gas_side import gas_environment, bartz_at_station
from heat_transfer.friction import friction_factor
from heat_transfer import fins
from heat_transfer.conduction_2d import solve_2d_section


@dataclass(frozen=True)
class Jacket:
    """Everything the march needs besides the geometry and the hot gas."""
    t_w: float                   # m      hot wall thickness
    k_w: float | Callable        # W/m-K  wall conductivity (float or WallConductivity k_w(T))
    p_l_in: float                # Pa     coolant pressure entering the jacket
    T_l_in: float                # K      coolant temperature entering the jacket
    eps_rough: float             # m      channel wall roughness (0 = smooth-wall fits)
    counterflow: bool            # coolant enters at the nozzle exit
    fluid: ModuleType            # coolant properties (coolant/ipa_props.py)
    hl: Callable                 # coolant-side correlation (heat_transfer/coolant_side.py)
    hl_name: str                 # its name in regen.yaml, for reports
    fins: bool = False           # lands as fins (heat_transfer/fins.py); False = book procedure
    entrance: bool = False       # h_l depends on distance from the coolant inlet; False = fully developed
    hg_margin: float = 1.0       # explicit multiplier on Bartz h_g (1.0 = nominal)
    rough_gnielinski: bool = False  # True = feed Colebrook rough Darcy xi into Gnielinski (optimistic)
    wall_material: str = "constant" # materials/__init__.py MATERIALS name, for reports
    t_jacket: float = 0.0           # m      outer closeout jacket thickness above channel roof (for 2D conduction)
    conduction_2d: bool = False     # True = solve 2D cross-section solid conduction instead of 1D wall + fins

    def __post_init__(self):
        if self.hg_margin <= 0:
            raise ValueError(f"hg_margin must be > 0, got {self.hg_margin}")

    def k_w_at(self, T: float) -> float:
        """Wall thermal conductivity [W/(m*K)] evaluated at temperature T [K]."""
        return float(self.k_w(T)) if callable(self.k_w) else float(self.k_w)

    def T_wl_from_flux(self, T_wg: float, q: float) -> float:
        """Coolant-side wall T_wl [K] satisfying int_{T_wl}^{T_wg} k_w(T) dT = q * t_w."""
        if hasattr(self.k_w, "solve_T_wl"):
            return self.k_w.solve_T_wl(T_wg, q, self.t_w)
        if callable(self.k_w):
            T_wl = T_wg - q * self.t_w / float(self.k_w(T_wg))
            for _ in range(30):
                T_next = T_wg - q * self.t_w / float(self.k_w(0.5 * (T_wg + T_wl)))
                if abs(T_next - T_wl) <= 1e-10:
                    return T_next
                T_wl = T_next
            return T_wl
        return T_wg - q * self.t_w / self.k_w


def build_case(cfg, jk, m_stations):
    """Step 1: coolant property table, engine sizing, contour, gas conditions."""
    jk.fluid.init(jk.p_l_in)    # check this
    eng = size_engine(cfg)
    x, r, dims = build_contour(eng, m_stations, cfg)  # check this
    gas = gas_environment(eng, x, r, dims, cfg)
    return eng, x, r, dims, gas


def coolant_order(m, jk):
    """Station indices in the order the coolant meets them."""
    return np.arange(m)[::-1] if jk.counterflow else np.arange(m)


# ============================== STATION BALANCE (steps 4-9) ================

def inlet_distance(i, chan, jk):
    """
    Distance the coolant has travelled along the channel to station i [m], for
    the entrance terms of the coolant correlation. inf with entrance effects
    off (fully developed). The inlet station gets half its own segment length,
    not 0, where the developing-flow terms would be infinite (our choice).
    """
    if not jk.entrance:
        return math.inf
    s = chan["s"]
    dist = (s[-1] - s[i]) if jk.counterflow else (s[i] - s[0])
    return max(dist, 0.5 * chan["ds"][i])


def coolant_area_factor(h_l, w, h, i, chan, jk, T_fin=None):
    """
    Fin factor phi at station i for a channel w x h, and the fin efficiency eta:
    q_l = h_l phi (T_wl - T_l). Fins off: (1, nan), the book's procedure.
    w and h are passed so the channel solver can try heights not yet in chan.
    k_w is evaluated at the fin mean temperature T_fin = 0.5 * (T_wl + T_l).
    """
    if not jk.fins:
        return 1.0, float("nan")
    k_fin = jk.k_w_at(T_fin)
    return fins.fin_factor(h_l, w, h, chan["r"][i], jk.t_w, chan["N"], k_fin, chan["ds"][i])


def station_fluxes(T_wg, i, T_l, gas, chan, mdot_chan, jk):
    """
    For a guessed T_wg at station i, the heat flux two ways:
        step 5  q_g = h_g (T_r - T_wg)
        step 6  int_{T_wl}^{T_wg} k_w(T) dT = q_g t_w  (reduces to T_wg - q_g t_w / k_w for constant k_w)
        step 7  h_l at the coolant temperature of the previous segment,
                fin factor phi with k_w(T_fin), T_fin = 0.5 * (T_wl + T_l) (1 with fins off)
        step 8  q_l = h_l phi (T_wl - T_l)
    Returns (q_g, q_l, h_g, h_l, T_wl, phi, eta).
    """
    h_g = jk.hg_margin * bartz_at_station(gas, i, T_wg)
    q_g = h_g * (gas["T_r"][i] - T_wg)
    T_wl = jk.T_wl_from_flux(T_wg, q_g)
    eD = (jk.eps_rough / chan["D_h"][i]) if jk.rough_gnielinski else 0.0
    h_l = jk.hl(T_l, T_wl, mdot_chan, chan["A_c"][i], chan["D_h"][i], jk.fluid,
                inlet_distance(i, chan, jk), eD=eD)
    T_fin = 0.5 * (T_wl + T_l)
    phi, eta = coolant_area_factor(h_l, chan["w"][i], chan["h"][i], i, chan, jk, T_fin=T_fin)
    q_l = h_l * phi * (T_wl - T_l)
    return q_g, q_l, h_g, h_l, T_wl, phi, eta


def residual(T_wg, i, T_l, gas, chan, mdot_chan, jk):
    """Step 8-9: zero when the gas-side and coolant-side fluxes agree."""
    q_g, q_l, *_ = station_fluxes(T_wg, i, T_l, gas, chan, mdot_chan, jk)
    return q_g - q_l


def solve_station(i, T_l, gas, chan, mdot_chan, jk):
    """
    Steps 4-9. The root is bracketed: at T_wg = T_l the gas side gives q > 0 and
    the coolant side q < 0; at T_wg = T_r the reverse (phi > 0 keeps the signs).
    Returns (T_wg, q, h_g, h_l, T_wl, phi, eta).
    """
    args = (i, T_l, gas, chan, mdot_chan, jk)
    T_wg = brentq(residual, T_l, gas["T_r"][i], args=args)
    q, _, h_g, h_l, T_wl, phi, eta = station_fluxes(T_wg, *args)
    return T_wg, q, h_g, h_l, T_wl, phi, eta


def advance_coolant(i, q, T_l, p_l, chan, mdot_chan, jk):
    """
    Step 10 over segment i:
        Eq. 6.39  T_l,i+1 = T_l,i + q dA / (m_dot cp),  dA = b ds
        Eq. 6.36  p_l,i+1 = p_l,i - 4 cf (ds / d) rho v^2 / 2
    Liquid properties updated at the new temperature before the pressure step.
    Returns (T_l_new, p_l_new, v, Re).
    """
    fluid = jk.fluid
    T_new = T_l + q * chan["b"][i] * chan["ds"][i] / (mdot_chan * fluid.cp(T_l))
    rho = fluid.rho(T_new)
    v = mdot_chan / (rho * chan["A_c"][i])
    Re = rho * v * chan["D_h"][i] / fluid.mu(T_new)
    cf = friction_factor(Re, jk.eps_rough / chan["D_h"][i])
    p_new = p_l - 4 * cf * (chan["ds"][i] / chan["D_h"][i]) * 0.5 * rho * v**2
    return T_new, p_new, v, Re


# ============================== MARCH (steps 3-11) =========================

def solve_station_2d(i, T_l, gas, chan, mdot_chan, jk, T_init=None):
    """
    Steps 4-9 with 2D conduction in the station's cross-section
    (heat_transfer/conduction_2d.py) instead of the planar wall + fin factor.
    Same Bartz h_g, same h_l correlation; h_l is evaluated separately for the
    floor, sidewall and roof at each face's own mean temperature.
    """
    eD = (jk.eps_rough / chan["D_h"][i]) if jk.rough_gnielinski else 0.0
    x_in = inlet_distance(i, chan, jk)
    return solve_2d_section(
        r=float(chan["r"][i]), t_w=jk.t_w, w=float(chan["w"][i]), h=float(chan["h"][i]),
        N=int(chan["N"]), t_jacket=jk.t_jacket, T_r=float(gas["T_r"][i]),
        h_g_fn=lambda T_wg: jk.hg_margin * bartz_at_station(gas, i, T_wg),
        T_l=T_l,
        h_l=lambda T_w: jk.hl(T_l, T_w, mdot_chan, chan["A_c"][i], chan["D_h"][i], jk.fluid, x_in, eD=eD),
        k_w=jk.k_w, pitch=float(chan["b"][i]), T_init=T_init)


def _march_2d(x, r, gas, chan, mdot_chan, jk):
    """
    march() with solve_station_2d() at every station. Differences in the output:
        T_wg, T_wl  the hottest point of the hot wall / wetted wall at the station
        phi         q / (h_l (T_wl_floor_avg - T_l)), h_l the wetted-area average
        eta_fin     nan (no fin model)
    plus the 2D-only arrays in keys_2d.
    """
    m = len(x)
    keys_2d = ("T_wg_ch", "T_wg_rib", "T_wg_avg", "dT_rib", "T_wl_floor_avg", "T_jacket_max",
               "frac_floor", "frac_side", "frac_roof", "h_floor", "h_side", "h_roof",
               "q_balance_err", "h_l_err")
    out: dict = {k: np.full(m, np.nan) for k in
                 ("q", "h_g", "h_l", "phi", "eta_fin", "T_wg", "T_wl", "T_l", "p_l", "v_l", "Re_l") + keys_2d}
    T_l, p_l = jk.T_l_in, jk.p_l_in
    T_init = None

    for i in coolant_order(m, jk):
        s = solve_station_2d(i, T_l, gas, chan, mdot_chan, jk, T_init)
        T_init = s.T_faces
        out["q"][i], out["h_g"][i], out["h_l"][i] = s.q_hot_avg, s.h_g_avg, s.h_l_avg
        out["phi"][i] = s.q_hot_avg / (s.h_l_avg * (s.T_wl_floor_avg - T_l))
        out["T_wg"][i], out["T_wl"][i] = s.T_wg_max, s.T_wl_max
        out["T_l"][i], out["p_l"][i] = T_l, p_l
        for k in keys_2d:
            out[k][i] = getattr(s, k)
        T_l, p_l, out["v_l"][i], out["Re_l"][i] = advance_coolant(
            i, s.q_hot_avg, T_l, p_l, chan, mdot_chan, jk)

    out["T_l_out"], out["p_l_out"] = T_l, p_l
    return out


def march(x, r, gas, chan, mdot_chan, jk):
    """
    Walk the passage in coolant order. Returns a dict of (m,) arrays indexed by
    geometry station (T_l, p_l are the values entering each segment), plus the
    jacket outlet state T_l_out, p_l_out.
    """
    if jk.conduction_2d:
        return _march_2d(x, r, gas, chan, mdot_chan, jk)

    m = len(x)
    out: dict = {k: np.full(m, np.nan) for k in
           ("q", "h_g", "h_l", "phi", "eta_fin", "T_wg", "T_wl", "T_l", "p_l", "v_l", "Re_l")}
    T_l, p_l = jk.T_l_in, jk.p_l_in

    for i in coolant_order(m, jk):
        T_wg, q, h_g, h_l, T_wl, phi, eta = solve_station(i, T_l, gas, chan, mdot_chan, jk)
        out["q"][i], out["h_g"][i], out["h_l"][i] = q, h_g, h_l
        out["phi"][i], out["eta_fin"][i] = phi, eta
        out["T_wg"][i], out["T_wl"][i] = T_wg, T_wl
        out["T_l"][i], out["p_l"][i] = T_l, p_l
        T_l, p_l, out["v_l"][i], out["Re_l"][i] = advance_coolant(
            i, q, T_l, p_l, chan, mdot_chan, jk)

    # Step 11: at the outlet manifold the dynamic pressure is lost, so the
    # manifold pressure is the static pressure of the last segment - p_l as is.
    out["T_l_out"], out["p_l_out"] = T_l, p_l
    return out
