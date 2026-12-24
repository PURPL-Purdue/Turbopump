"""
Channel height sizing - procedure 6.5.2 run with T_wg as the input (inverse of
jacket/march.py).

The march takes the channel (N, w, h) and finds T_wg. This takes N, w and a
target T_wg and finds the channel height h at every station. The book allows
d = d(x) ("there is a tendency to want to decrease d in the throat region"),
and this picks it station by station.

At each station, with T_wg fixed at the target, steps 5-6 are explicit:
    step 5  h_g at T_wg (Bartz, Eq. 6.13),  q = h_g (T_r - T_wg)
    step 6  T_wl = T_wg - q t_w / k_w
and steps 7-8 become the condition the channel has to meet:
    h_l(h) phi(h) = h_l_req = q / (T_wl - T_l)
h_l from the regen.yaml correlation, phi the fin factor (1 with fins off,
heat_transfer/fins.py with jacket.fin_conduction on). The root-find varies h
only; q, T_wl and h_l_req don't depend on it.

Without fins a shorter channel is faster and has a smaller D_h, so h_l rises
monotonically as h falls. With fins a shorter channel also loses fin area, so
h_l phi can peak inside the range. The search scans N_SCAN heights, takes the
tallest one that meets the target and refines it with brentq. That is the
TALLEST channel that holds T_wg at the target, i.e. the one with the least
pressure drop.

If the target can't be met inside [h_min, h_max] the height is clamped:
    h_max  station runs cooler than the target even with the tallest channel
    h_min  even the shortest channel can't hold the target (T_wg runs hot)
    best   no height holds the target; the coolest height (the peak of
           h_l phi) is used and T_wg runs hot. Only possible with fins on.
Step 10 (coolant temperature update) then uses the actual heat flux at the
chosen height, so the next station sees the right coolant temperature.

With jacket.conduction_2d on, the target is for the hottest point of the hot
wall from the 2D cross-section solve. The search above still picks the height,
but at each station its target is lowered by (2D peak T_wg - 1D T_wg) at that
same height, repeated until the difference stops changing (height_for_target_2d()).

Run the result through jacket.march.march() so every temperature and pressure
reported comes from the standard procedure.
"""
import math
import numpy as np
from scipy.optimize import brentq

from heat_transfer.gas_side import bartz_at_station
from jacket.geometry import channel_geometry, set_station_height
from jacket.march import (solve_station, solve_station_2d, advance_coolant, coolant_order,
                          coolant_area_factor, inlet_distance)

N_SCAN = 60   # heights scanned per station, log-spaced over [h_min, h_max]
TOL_2D = 0.05  # K, how closely the 2D peak T_wg has to meet the target
EDGE_2D = 5e-6 # m, height kept clear of a jump in 2D peak T_wg (height_for_target_2d)


def height_for_target(i, T_l, gas, chan, mdot_chan, w, T_target, h_min, h_max, jk):
    """
    Channel height at station i that makes T_wg = T_target. chan supplies the
    station's r, N and ds for the fin factor.
    Returns (h, status), status 'ok', 'h_max', 'h_min' or 'best'.
    """
    T_r = gas["T_r"][i]
    if T_target >= T_r:
        return h_max, "h_max"                        # gas can't heat the wall that far

    h_g = jk.hg_margin * bartz_at_station(gas, i, T_target)
    q = h_g * (T_r - T_target)                       # step 5
    T_wl = jk.T_wl_from_flux(T_target, q)            # step 6
    if T_wl <= T_l:
        return h_min, "h_min"                        # wall conduction alone uses up the budget
    h_l_req = q / (T_wl - T_l)                       # steps 7-8 as a requirement
    x_in = inlet_distance(i, chan, jk)               # entrance terms, inf if off
    T_fin = 0.5 * (T_wl + T_l)

    def excess(h):
        """Coolant side's effective h_l (h_l phi) minus the required one, at height h."""
        A_c = w * h
        D_h = 4 * A_c / (2 * (w + h))                # Eq. 6.18
        eD = (jk.eps_rough / D_h) if jk.rough_gnielinski else 0.0
        h_l = jk.hl(T_l, T_wl, mdot_chan, A_c, D_h, jk.fluid, x_in, eD=eD)
        phi, _ = coolant_area_factor(h_l, w, h, i, chan, jk, T_fin=T_fin)
        return h_l * phi - h_l_req

    # Scan the range first. Without fins excess only falls as h rises, but with
    # fins a taller channel also adds fin area, so it can peak inside the range.
    # The scan finds the tallest height that still meets the target, and
    # brentq refines it between the two scan points around it.
    hs = np.geomspace(h_min, h_max, N_SCAN)
    ex = np.array([excess(h) for h in hs])
    if ex[-1] >= 0:
        return h_max, "h_max"
    ok = np.nonzero(ex >= 0)[0]
    if ok.size == 0:                                 # no height meets the target
        k = int(np.argmax(ex))                       # the coolest one instead
        return hs[k], ("h_min" if k == 0 else "best")
    j = ok[-1]                                       # tallest scan point that meets it
    h: float = brentq(excess, hs[j], hs[j + 1], xtol=1e-7)   # type: ignore[assignment]  (scipy stub: may be a tuple with full_output)
    return h, "ok"


def height_for_target_2d(i, T_l, gas, chan, mdot_chan, w, T_target, h_min, h_max, jk, dT0=0.0, T_init=None):
    """
    height_for_target() for the 2D peak T_wg. dT = (2D peak - 1D) T_wg at the
    chosen height; the 1D search aims at T_target - dT. dT0 is the first guess
    (the previous station's dT). Leaves the height in chan.
    Returns (h, status, 2D section result, dT). 'best' is the height where the
    1D h_l phi peaks, which is close to but not exactly the coolest in 2D.
    """
    dT, prev, cool, hot = dT0, None, None, None
    for n in range(30):
        h, st = height_for_target(i, T_l, gas, chan, mdot_chan, w, T_target - dT, h_min, h_max, jk)
        set_station_height(chan, i, h)
        s = solve_station_2d(i, T_l, gas, chan, mdot_chan, jk, T_init)
        T_init = s.T_faces
        if st == "ok":                               # 1D T_wg is T_target - dT by construction
            dT_new = dT + s.T_wg_max - T_target
            if s.T_wg_max > T_target:
                hot = h if hot is None else min(hot, h)
            elif cool is None or h > cool[0]:
                cool = (h, st, s, dT_new)
        else:
            dT_new = s.T_wg_max - solve_station(i, T_l, gas, chan, mdot_chan, jk)[0]
        if abs(dT_new - dT) < TOL_2D or (st != "ok" and (h, st) == prev):
            return h, st, s, dT_new
        # The 2D peak can jump a few K with height where a face crosses T_pc, and the
        # target can sit inside the jump. Then bisect to the cool edge of it and stay
        # EDGE_2D below, so march() can't land on the hot side from round-off.
        if n >= 3 and cool is not None and hot is not None and hot > cool[0]:
            while hot - cool[0] > 0.5 * EDGE_2D and T_target - cool[2].T_wg_max > TOL_2D:
                h = 0.5 * (cool[0] + hot)
                set_station_height(chan, i, h)
                s = solve_station_2d(i, T_l, gas, chan, mdot_chan, jk, T_init)
                if s.T_wg_max > T_target:
                    hot = h
                else:
                    cool = (h, "ok", s, s.T_wg_max - solve_station(i, T_l, gas, chan, mdot_chan, jk)[0])
            if T_target - cool[2].T_wg_max > TOL_2D:
                h = max(h_min, cool[0] - EDGE_2D)
                set_station_height(chan, i, h)
                s = solve_station_2d(i, T_l, gas, chan, mdot_chan, jk, T_init)
                cool = (h, "ok", s, s.T_wg_max - solve_station(i, T_l, gas, chan, mdot_chan, jk)[0])
            set_station_height(chan, i, cool[0])
            return cool
        dT, prev = dT_new, (h, st)
    raise RuntimeError(f"2D channel sizing didn't settle at station {i} (h {h*1e3:.3f} mm, {st})")


def size_heights(x, r, gas, N, mdot_chan, w, T_target, h_min, h_max, jk, max_expand_deg=None):
    """
    March in coolant order picking h at each station, updating the coolant
    temperature with the actual heat flux at that height (step 10, Eq. 6.39).

    If max_expand_deg is given (e.g. 7.0 deg, classical diffuser rule of thumb;
    actual stall freedom verified in Fluent CHT), caps how fast channel height
    may grow along the coolant flow direction:
        h[i] <= h[i_prev] + tan(max_expand_deg) * |s[i] - s[i_prev]|
    Stations limited by this slope cap get status 'dh_ds' (instead of 'h_max').
    Contractions entering the throat are uncapped (favorable pressure gradient).

    Returns (h, status), both (m,) indexed by geometry station.
    """
    if max_expand_deg is not None and not (0.0 < max_expand_deg < 90.0):
        raise ValueError(f"max_expand_deg must be in (0, 90) or None, got {max_expand_deg}")
    tan_lim = math.tan(math.radians(max_expand_deg)) if max_expand_deg is not None else None

    m = len(x)
    chan = channel_geometry(x, r, N, w, h_max, jk.t_w)
    status = np.empty(m, dtype=object)
    T_l, p_l = jk.T_l_in, jk.p_l_in
    i_prev = None
    h_prev = None
    dT, T_init = 0.0, None                           # 2D only: carried to the next station

    for i in coolant_order(m, jk):
        if tan_lim is not None and h_prev is not None:
            ds_step = abs(float(chan["s"][i] - chan["s"][i_prev]))
            h_cap = max(h_min, min(h_max, h_prev + tan_lim * ds_step))
        else:
            h_cap = h_max
        if jk.conduction_2d:
            h, st, s2, dT = height_for_target_2d(i, T_l, gas, chan, mdot_chan, w, T_target,
                                                 h_min, h_cap, jk, dT, T_init)
            q, T_init = s2.q_hot_avg, s2.T_faces
        else:
            h, st = height_for_target(i, T_l, gas, chan, mdot_chan, w, T_target, h_min, h_cap, jk)
            set_station_height(chan, i, h)
            _, q, *_ = solve_station(i, T_l, gas, chan, mdot_chan, jk)
        if st == "h_max" and h_cap < h_max - 1e-12:
            st = "dh_ds"
        status[i] = st
        T_l, p_l, _, _ = advance_coolant(i, q, T_l, p_l, chan, mdot_chan, jk)
        i_prev, h_prev = i, h

    return chan["h"].copy(), status
