"""
Checks for the 2D conduction option (heat_transfer/conduction_2d.py, jacket.conduction_2d).

    python tests/test_conduction_2d.py                 all of them, one after the other (~2 min)
    python tests/test_conduction_2d.py grid fe_ref     only the named ones

Every check asserts what its PASS line says. The CHT comparisons read the Fluent
extracts next to this repo (../cht_runs, or the REGEN_CHT_RUNS environment
variable) and report SKIPPED when they aren't there.
"""
import copy
import math
import os
import pathlib
import sys

import numpy as np
from scipy.optimize import brentq

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "tests")]

import fe_reference
import jacket.march as jm
import materials
from design import cases
from design.run import solve
from heat_transfer.conduction_2d import solve_2d_section
from heat_transfer.gas_side import bartz_at_station

CHT_DIR = pathlib.Path(os.environ.get("REGEN_CHT_RUNS", ROOT.parent / "cht_runs"))
CHT = {"in718_smooth": CHT_DIR / "in718_smooth/result/in718_smooth_extracted.npz",
       "d1_smooth": CHT_DIR / "d1_smooth/corrected_run/d1_smooth_corrected_extracted.npz"}
# saved case + wall material that each CHT run modelled (d1_smooth: constant k = 284)
CHT_CASE = {"in718_smooth": ("inconel_design", dict(wall_material="in718")),
            "d1_smooth": ("baseline", dict(wall_material="constant", k_wall_W_mK=284))}


# ------------------------------------------------------------------ helpers
def frozen(name, two_d=True, **jacket):
    """A saved case on its own saved channel geometry, with jacket settings changed. Smooth, hg_margin as saved."""
    cfg = copy.deepcopy(cases.load(name)[0])
    cfg["jacket"].update(jacket, conduction_2d=two_d)
    cfg["wall_temp_solver"]["geometry_file"] = f"cases/{name}/channel_geometry.csv"
    return cfg


def run_logged(cfg, mode="wall"):
    """solve(), plus every 2D section call of the final march: [(inputs, result)] by station index."""
    log, orig = [], jm.solve_2d_section

    def spy(**kw):
        s = orig(**kw)
        log.append((kw, s))
        return s
    jm.solve_2d_section = spy
    try:
        res = solve(cfg, mode)
    finally:
        jm.solve_2d_section = orig
    return res, dict(zip(jm.coolant_order(len(res.x), res.jk), log[-len(res.x):]))


def near(x, x_mm):
    return int(np.argmin(np.abs(x * 1e3 - x_mm)))


def cht_slice(z, x_mm, half=1.0):
    """Area-weighted CHT values within +-half mm of x: channel / land strip (inner / outer 10%) and wetted faces."""
    m = np.abs(z["fc_hw"][:, 0] * 1e3 - x_mm) < half
    th = np.abs(np.arctan2(z["fc_hw"][m, 1], z["fc_hw"][m, 2]))
    lo, hi = np.percentile(th, [10, 90])
    T, A = z["T_hw"][m], z["A_hw"][m]
    out = dict(T_ch=np.average(T[th <= lo], weights=A[th <= lo]), T_rib=np.average(T[th >= hi], weights=A[th >= hi]))
    m = np.abs(z["fc_w"][:, 0] * 1e3 - x_mm) < half
    y, rad = np.abs(z["fc_w"][m, 1]), np.hypot(z["fc_w"][m, 1], z["fc_w"][m, 2])
    Tw, Aw, Qw = z["T_w"][m], z["A_w"][m], z["Q_w"][m]
    c = np.abs(z["ccf"][:, 0] * 1e3 - x_mm) < half
    mass = np.abs(z["rho_c"][c] * z["u_c"][c]) * z["Vf"][c]
    out["T_b"] = float(np.sum(mass * z["Tf_c"][c]) / np.sum(mass))
    side = y.max() - y < 1e-5
    low = rad < 0.5 * (rad.min() + rad.max())
    for k, f in (("floor", ~side & low), ("side", side), ("roof", ~side & ~low)):
        T_f = np.average(Tw[f], weights=Aw[f])
        out[f"T_{k}"] = T_f
        out[f"h_{k}"] = abs(Qw[f].sum()) / (Aw[f].sum() * (T_f - out["T_b"]))
        out[f"frac_{k}"] = Qw[f].sum() / Qw.sum()
    return out


# ------------------------------------------------------------------ the solid solver
def test_1d_limit():
    """No land (w = pitch): must equal the planar wall solution, for all materials."""
    res = solve(frozen("inconel_design", two_d=False), "wall")
    i, t_w, N, T_l, h_l = near(res.x, 252.5), 0.7e-3, 82, 310.0, 22000.0
    r, T_r = float(res.r[i]), float(res.gas["T_r"][i])
    pitch = 2 * math.pi * (r + t_w) / N
    hg = lambda T: 1.3 * bartz_at_station(res.gas, i, T)
    worst = 0.0
    for k in (materials.get("constant", 22.0), materials.get("in718"), materials.get("in625"), materials.get("grcop42")):
        q = lambda T: float(hg(T)) * (T_r - T)
        T_1d = brentq(lambda T: q(T) - h_l * (k.solve_T_wl(T, q(T), t_w) - T_l), T_l, T_r)
        s = solve_2d_section(r, t_w, pitch, 1.2e-3, N, 4e-3, T_r, hg, T_l, h_l, k, h_floor=h_l, h_side=0.0,
                             h_roof=0.0, pitch=pitch)
        worst = max(worst, abs(s.T_wg_ch - T_1d), abs(s.T_wg_rib - T_1d),
                    abs(s.T_wl_floor_avg - k.solve_T_wl(T_1d, q(T_1d), t_w)))
    assert worst < 1e-3, worst
    return f"land -> 0 equals the planar wall within {worst:.1e} K (4 materials)"


SECTIONS = (("inconel_design", "in718", (100.0, 190.0, 252.5, 266.0)), ("baseline", "grcop42", (100.0, 252.5)))


def test_grid():
    """Twice the cells in both directions, same boundary conditions."""
    worst = 0.0
    for name, mat, xs in SECTIONS:
        res, log = run_logged(frozen(name, wall_material=mat))
        for x in xs:
            kw, s = log[near(res.x, x)]
            f = solve_2d_section(**{**kw, "h_l": 1.0, "h_floor": s.h_floor, "h_side": s.h_side, "h_roof": s.h_roof,
                                    "T_init": None}, mesh_scale=2)
            worst = max(worst, *(abs(getattr(f, k) - getattr(s, k)) for k in ("T_wg_ch", "T_wg_rib", "T_wl_max")))
    assert worst < 0.5, worst
    return f"doubling the mesh moves T_wg and T_wl by at most {worst:.2f} K (6 sections)"


def test_fe_ref():
    """Independent finite-element solver, same boundary conditions; and what the flat section costs."""
    worst = worst_Q = 0.0
    wedge = []
    for name, mat, xs in SECTIONS:
        res, log = run_logged(frozen(name, wall_material=mat))
        for x in xs:
            kw, s = log[near(res.x, x)]
            a = {k: kw[k] for k in ("r", "t_w", "w", "h", "t_jacket", "N", "pitch", "T_r", "h_g_fn", "T_l", "k_w")}
            f = fe_reference.solve(**a, h_faces=(s.h_floor, s.h_side, s.h_roof))
            t = fe_reference.solve(**a, h_faces=(s.h_floor, s.h_side, s.h_roof), wedge=True)
            worst = max(worst, abs(f["T_ch"] - s.T_wg_ch), abs(f["T_rib"] - s.T_wg_rib), abs(f["T_wl_max"] - s.T_wl_max))
            worst_Q = max(worst_Q, abs(f["Q_hot"] / s.Q_hot - 1))
            wedge.append(s.T_wg_max - max(t["T_ch"], t["T_rib"]))
    assert worst < 1.0 and worst_Q < 3e-3, (worst, worst_Q)
    assert min(wedge) > 0 and max(wedge) < 20, wedge
    return (f"finite elements agree within {worst:.2f} K and {100*worst_Q:.2f}% heat; flat section reads "
            f"{min(wedge):.0f}-{max(wedge):.0f} K hotter than the true wedge")


# ------------------------------------------------------------------ coolant coupling
def test_coupling():
    """Every station: heat in = heat out, each face's h_l is the correlation at that face's temperature,
    and the coolant enthalpy rise equals the heat put in."""
    msg = []
    for name, mat in (("inconel_design", "in718"), ("baseline", "grcop42"), ("rough_wall_design", "grcop42")):
        res, log = run_logged(frozen(name, wall_material=mat))
        o = res.out
        bal = float(np.max(o["q_balance_err"]))
        face = max(abs(kw["h_l"](T) / h - 1) for kw, s in log.values() for T, h in
                   ((s.T_wl_floor_avg, s.h_floor), (s.T_wl_side_avg, s.h_side), (s.T_wl_roof_avg, s.h_roof)))
        Q = sum(o["q"][i] * res.chan["b"][i] * res.chan["ds"][i] for i in log)
        dH = res.mdot_chan * (res.jk.fluid.h(o["T_l_out"]) - res.jk.fluid.h(res.jk.T_l_in))
        assert bal < 1e-10 and face < 1e-6 and abs(dH / Q - 1) < 0.01, (name, bal, face, dH / Q)
        assert all(np.all(np.isfinite(o[k])) for k in o if k not in ("eta_fin",)), name
        msg.append(f"{name}: balance {bal:.0e}, h_l {face:.0e}, enthalpy {100*(dH/Q-1):+.2f}%")
    return "; ".join(msg)


def test_hottest():
    """An h_l(T) with a dip gives several solutions. Must return the hottest, from any starting guess."""
    a = dict(r=0.06, t_w=0.7e-3, w=1.2e-3, h=2.6e-3, N=82, t_jacket=4e-3, T_r=3000.0, h_g_fn=lambda T: 1500.0 + 0 * T,
             T_l=300.0, k_w=materials.get("in718"))
    n_multi = 0
    for depth in (0.0, 0.2, 0.35, 0.5, 0.65):
        hl = lambda T: 14000.0 * (1 - depth * math.exp(-((T - 460.0) / 12.0) ** 2))
        s = solve_2d_section(**a, h_l=hl)
        got = [solve_2d_section(**a, h_l=hl, T_init=g).T_wg_max for g in ((600.0, 350.0), (1100.0, 460.0), (1100.0, 700.0))]
        assert max(abs(g - s.T_wg_max) for g in got) < 0.01, (depth, s.T_wg_max, got)
        # scan the side h with the solved floor / roof h: no crossing may lie on the hotter (lower h) side
        vs = np.linspace(0.45, 1.6, 231) * s.h_side
        g = [hl(solve_2d_section(**a, h_l=1.0, h_floor=s.h_floor, h_side=v, h_roof=s.h_roof).T_wl_side_avg) - v for v in vs]
        cross = [0.5 * (vs[j] + vs[j + 1]) for j in range(len(vs) - 1) if g[j] * g[j + 1] <= 0]
        n_multi += len(cross) > 1
        assert min(cross) > s.h_side * 0.99, (depth, s.h_side, cross)
    assert n_multi > 0, "none of the synthetic cases had several solutions, so this tested nothing"
    return f"hottest solution found from 4 starting guesses ({n_multi} of 5 synthetic cases had several)"


# ------------------------------------------------------------------ channel sizing
def _sizing(name, mat):
    cfg = copy.deepcopy(cases.load(name)[0])
    cfg["jacket"].update(wall_material=mat, conduction_2d=True)
    res = solve(cfg, "channel")
    ok = res.status == "ok"
    d = res.out["T_wg"][ok] - res.T_limit
    assert ok.sum() > 20, ok.sum()
    assert d.max() < 0.1 and d.min() > -5.0, (d.min(), d.max())
    assert np.mean(np.abs(d) < 0.1) > 0.95
    return (f"{ok.sum()} stations marked ok have a 2D peak T_wg {d.min():+.2f} to {d.max():+.2f} K "
            f"from the {res.T_limit:.0f} K target")


def test_sizing_in718():
    return _sizing("inconel_design", "in718")


def test_sizing_grcop():
    return _sizing("baseline", "grcop42")


# ------------------------------------------------------------------ against 3D CHT
def test_cht_solid():
    """The solid alone: CHT's own h on each face and bulk temperature go in, wall temperatures come out."""
    if not all(p.exists() for p in CHT.values()):
        return None
    msg = []
    for run, xs in (("in718_smooth", (100.0, 253.1)), ("d1_smooth", (100.0, 252.5))):
        name, jk = CHT_CASE[run]
        res, z = solve(frozen(name, two_d=False, **jk), "wall"), np.load(CHT[run], allow_pickle=True)
        for x in xs:
            i, t = near(res.x, x), cht_slice(z, x)
            s = solve_2d_section(
                float(res.r[i]), res.jk.t_w, float(res.chan["w"][i]), float(res.chan["h"][i]), int(res.N), res.jk.t_jacket,
                float(res.gas["T_r"][i]), lambda T: res.jk.hg_margin * bartz_at_station(res.gas, i, T), t["T_b"],
                t["h_floor"], res.jk.k_w, h_floor=t["h_floor"], h_side=t["h_side"], h_roof=t["h_roof"])
            d = [s.T_wg_ch - t["T_ch"], s.T_wg_rib - t["T_rib"], s.T_wl_floor_avg - t["T_floor"]]
            split = max(abs(s.frac_floor - t["frac_floor"]), abs(s.frac_side - t["frac_side"]))
            assert max(map(abs, d)) < 12 and split < 0.03, (run, x, d, split)
            msg.append(f"{run} x={x:.0f}: ch {d[0]:+.1f} rib {d[1]:+.1f} floor {d[2]:+.1f} K, split {100*split:.1f}%")
    return "2D - CHT: " + "; ".join(msg)


def test_cht_coupled():
    """The whole tool against CHT. This is where h_l is predicted, and it is NOT close everywhere:
    the bounds are what it does today, so that a change for the worse shows up. Not an accuracy claim."""
    if not all(p.exists() for p in CHT.values()):
        return None
    msg = []
    for run, band, peak in (("in718_smooth", 120.0, 60.0), ("d1_smooth", 110.0, 80.0)):
        name, jk = CHT_CASE[run]
        z, x_st = np.load(CHT[run], allow_pickle=True), (30, 60, 100, 150, 190, 220, 240, 252.5, 266, 280, 300)
        r2, r1 = solve(frozen(name, **jk), "wall"), solve(frozen(name, two_d=False, **jk), "wall")
        x, d = r2.x * 1e3, []
        print(f"    {run}: peak T_wg, K\n      x mm    CHT     2D     1D   CHT-2D")
        for xs in x_st:
            t = cht_slice(z, xs)
            c, a, b = max(t["T_ch"], t["T_rib"]), np.interp(xs, x, r2.out["T_wg"]), np.interp(xs, x, r1.out["T_wg"])
            d.append(c - a)
            print(f"    {xs:6.1f} {c:6.0f} {a:6.0f} {b:6.0f} {c-a:+8.0f}")
        dp = z["T_hw"].max() - r2.out["T_wg"].max()
        assert max(map(abs, d)) < band and abs(dp) < peak, (run, d, dp)
        msg.append(f"{run}: CHT-2D {min(d):+.0f} to {max(d):+.0f} K along the wall, {dp:+.0f} K on the maximum")
    return "; ".join(msg)


# ------------------------------------------------------------------ nothing else moved
def test_1d_unchanged():
    """2D off: the saved cases reproduce the numbers stored with them."""
    for name in ("baseline", "inconel_design"):
        cfg, meta = cases.load(name)
        new = {r["name"]: r["value"] for r in solve(cfg, meta["mode"]).rows}
        for r in meta["design_check"]:
            assert abs(new[r["name"]] - r["value"]) < 1e-9, (name, r["name"], new[r["name"]], r["value"])
    return "saved cases baseline and inconel_design reproduce exactly with 2D off"


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    tests = {k[5:]: v for k, v in globals().items() if k.startswith("test_")}
    unknown = set(sys.argv[1:]) - set(tests)
    if unknown:
        sys.exit(f"no such test: {', '.join(unknown)}. Tests: {', '.join(tests)}")
    failed = 0
    for n in sys.argv[1:] or tests:
        try:
            m = tests[n]()
            print(f"{'SKIPPED' if m is None else 'PASS':8s}{n}: {m or 'CHT extracts not found in ' + str(CHT_DIR)}", flush=True)
        except AssertionError as e:
            failed += 1
            print(f"FAIL    {n}: {e}", flush=True)
    sys.exit(1 if failed else 0)
