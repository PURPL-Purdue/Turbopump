from __future__ import annotations

import io

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Arc, Patch
from PIL import Image

from . import turbine_classes as tc

import dataclasses
import json
import math
import re
from datetime import datetime
from typing import Optional



def add_angle_annotation(ax, origin, angle1, angle2, radius, label):
    """Draw a circular arc showing the angle between angle1 and angle2."""
    a1 = np.degrees(angle1)
    a2 = np.degrees(angle2)

    start = min(a1, a2)
    end = max(a1, a2)

    arc = Arc(
        origin,
        2 * radius,
        2 * radius,
        angle=0,
        theta1=start,
        theta2=end,
        color="k",
        linewidth=1,
    )
    ax.add_patch(arc)

    mid_angle = np.radians((start + end) / 2)
    label_x = origin[0] + 1.2 * radius * np.cos(mid_angle)
    label_y = origin[1] + 1.2 * radius * np.sin(mid_angle)

    ax.text(label_x, label_y, label, fontsize=10, ha="center", va="center")


def plot_velocity_triangles(
    v1, v2, u, w1, w2, chord_length, inclination_angle, beta1, beta2, alpha1, alpha2, u2=None,
    PLOT_AT_ONCE=False, PLOT_WINDOW=None, NO_VIS=False, RETURN_IMAGE=False 
):
    """Combined velocity triangles: inlet (1) and exit (2) share one origin.

    Axes: x = axial, y = tangential (blade speed U points +y).
    Angles (radians) are measured from the axial (+x) axis, positive toward +y,
    and may be negative. Relation used for both stations:  v = w + u.
    `inclination_angle` is kept for call compatibility but is no longer used.
    `u2` is the exit blade speed (defaults to `u`).
    """
    if u2 is None:
        u2 = u
    fig, ax = plt.subplots()
    ax.set_aspect("equal")
    ax.grid(False)

    def vec(mag, ang):
        return np.array([mag * np.cos(ang), mag * np.sin(ang)])

    v1_vec, v2_vec = vec(v1, alpha1), vec(v2, alpha2)
    w1_vec, w2_vec = vec(w1, beta1), vec(w2, beta2)
    u1_vec, u2_vec = np.array([0.0, u]), np.array([0.0, u2])

    # Scaling
    max_mag = max(np.linalg.norm(x) for x in (v1_vec, v2_vec, w1_vec, w2_vec, u1_vec, u2_vec))
    scale_factor = 2 * chord_length / max_mag
    v1_vec, v2_vec, w1_vec, w2_vec, u1_vec, u2_vec = (
        x * scale_factor for x in (v1_vec, v2_vec, w1_vec, w2_vec, u1_vec, u2_vec)
    )

    origin = np.zeros(2)

    def arrow(start, vector, color, label):
        ax.quiver(start[0], start[1], vector[0], vector[1],
                  angles="xy", scale_units="xy", scale=1, color=color, label=label)

    # station 1 (inlet): bright colours
    arrow(origin, w1_vec, "r", f"w1 = {w1:.3f} m/s")
    arrow(w1_vec, u1_vec, "b", f"u1 = {u:.3f} m/s")
    arrow(origin, v1_vec, "g", f"v1 = {v1:.3f} m/s")

    # station 2 (exit): same origin, darker colours
    arrow(origin, w2_vec, "darkred", f"w2 = {w2:.3f} m/s")
    arrow(w2_vec, u2_vec, "navy", f"u2 = {u2:.3f} m/s")
    arrow(origin, v2_vec, "darkgreen", f"v2 = {v2:.3f} m/s")

    # force everything into view (quiver does not autoscale)
    tips = np.array([origin, v1_vec, v2_vec, w1_vec, w2_vec,
                     w1_vec + u1_vec, w2_vec + u2_vec])
    pad = 0.15 * max(np.ptp(tips[:, 0]), np.ptp(tips[:, 1]))
    ax.set_xlim(tips[:, 0].min() - pad, tips[:, 0].max() + pad)
    ax.set_ylim(tips[:, 1].min() - pad, tips[:, 1].max() + pad)

    # angle annotations, all at the common origin, nested radii
    r0 = 0.4 * chord_length
    add_angle_annotation(ax, (0, 0), 0, alpha1, r0 * 1.0, r"$\alpha_1$")
    add_angle_annotation(ax, (0, 0), 0, beta1, r0 * 0.6, r"$\beta_1$")
    add_angle_annotation(ax, (0, 0), 0, alpha2, r0 * 0.8, r"$\alpha_2$")
    add_angle_annotation(ax, (0, 0), 0, beta2, r0 * 0.4, r"$\beta_2$")

    # velocity legend
    leg1 = ax.legend(loc="upper left", title="Velocities")
    ax.add_artist(leg1)

    # angle legend as proxy patch
    angle_info = (
        r"$\alpha_1$ = " + f"{np.degrees(alpha1):.1f}°\n"
        r"$\beta_1$ = " + f"{np.degrees(beta1):.1f}°\n"
        r"$\alpha_2$ = " + f"{np.degrees(alpha2):.1f}°\n"
        r"$\beta_2$ = " + f"{np.degrees(beta2):.1f}°"
    )
    proxy = Patch(facecolor="none", edgecolor="none", label=angle_info)
    leg2 = ax.legend(handles=[proxy], loc="center left", bbox_to_anchor=(1.02, 0.5),
                     title="Angles", frameon=True, borderpad=1.2)
    ax.add_artist(leg2)

    # keep ticks, hide labels & numbers
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_title("Velocity Triangles")

    img = None
    if RETURN_IMAGE:
        fig.set_size_inches(8, 10)
        buf = io.BytesIO()
        fig.savefig(buf, format="png")
        buf.seek(0)
        img = Image.open(buf)

    if not NO_VIS:
        if not PLOT_AT_ONCE:
            plt.show()
        else:
            PLOT_WINDOW.addPlot("Velocity Triangles", plt.gcf())
    else:
        plt.close(fig)

    return img



def plot_stage_velocity_triangles(stage: tc.Stage, res: tc.StageResult, chord_length=None, **kwargs):
    """Convenience wrapper: rotor inlet (station 2) and exit (station 3) from stage_eval."""
    ex, r = res.extras, res.rotor_state
    chord_length = chord_length or (stage.rotor.c or 1.0)
    Wt3 = ex["Vt3"] - ex["U3"]                       # = -W3*sin(beta3)
    beta3_signed = np.arctan2(Wt3, ex["Vx3"])
    return plot_velocity_triangles(
        v1=r.v2, v2=r.v3, u=ex["U2"], w1=r.w2, w2=r.w3,
        chord_length=chord_length, inclination_angle=0.0,
        beta1=np.radians(r.beta2), beta2=beta3_signed,
        alpha1=np.radians(r.alpha2), alpha2=np.radians(r.alpha3),
        u2=ex["U3"], **kwargs,
    )


def plot_ts_diagram(stage, res, show_relative=False, show_ideal=True,
                    n_extra_isobars=4, 
                    PLOT_AT_ONCE=False, PLOT_WINDOW=None, NO_VIS=False, RETURN_IMAGE=False):
    """T-s diagram of a turbine stage from stage_eval results.

    Isobars are approximate: ideal gas with the stage-averaged constant cp, R used in
    stage_eval, s measured relative to the inlet stagnation state (s01 = 0):
        s(T, P) = cp*ln(T/T01) - R*ln(P/P01)

    Drawn:
      solid black   : actual static path 01 -> 2 -> 3
      dashed grey   : isentropic paths (01 -> 2s -> 3ss, and 2 -> 3s)
      dash-dot red  : stagnation path 01 -> 02 -> 03
      dotted        : static-to-stagnation links (2 -> 02, 3 -> 03), constant s
      thin curves   : isobars through the stage states (+ a few evenly spaced extras)
    show_relative adds the relative stagnation states 02rel / 03rel.
    """
    ex = res.extras
    cp, R = ex["cp"], ex["R"]
    T01, P01 = stage.T01, stage.P01
    S, Rr, St = res.stator_state, res.rotor_state, res

    def s_of(T, P):
        return cp * np.log(T / T01) - R * np.log(P / P01)

    # name -> (T, P, kind)
    pts = {
        "01":  (T01, P01, "stag"),
        "2s":  (S.T2_is, stage.P2, "ideal"),
        "02srel": (Rr.T02_rel_is, Rr.P02_rel, "ideal"),
        "02rel": (Rr.T02_rel, Rr.P02_rel, "rel"),
        "2":   (S.T2, stage.P2, "static"),
        "02":  (S.T02, S.P02, "stag"),
        "3s":  (Rr.T3_is, stage.P3, "ideal"),
        "3":   (Rr.T3, stage.P3, "static"),
        "03":  (Rr.T03, Rr.P03, "stag"),
        "03rel": (Rr.T03_rel, Rr.P03_rel, "rel"),
        "03srel": (Rr.T03_rel_is, Rr.P03_rel, "ideal"),
    }
    if show_ideal:
        pts["3ss"] = (St.T3ss, stage.P3, "ideal")
        pts["03ss"] = (T01 * (Rr.P03 / P01) ** ((ex["gamma"] - 1) / ex["gamma"]), Rr.P03, "ideal")
    if show_relative:
        pts["02rel"] = (Rr.T02_rel, Rr.P02_rel, "rel")
        pts["03rel"] = (Rr.T03_rel, Rr.P03_rel, "rel")
    xy = {k: (s_of(T, P), T) for k, (T, P, _) in pts.items()}


    fig, ax = plt.subplots(figsize=(8, 7))
    
    # axis ranges
    ss = np.array([v[0] for v in xy.values()])
    TT = np.array([v[1] for v in xy.values()])
    ds, dT = np.ptp(ss) or 1.0, np.ptp(TT) or 1.0
    s_lo, s_hi = ss.min() - 0.25 * ds, ss.max() + 0.35 * ds
    T_lo, T_hi = TT.min() - 0.20 * dT, TT.max() + 0.15 * dT
    s_grid = np.linspace(s_lo, s_hi, 200)

    def isobar(P):
        return T01 * np.exp((s_grid + R * np.log(P / P01)) / cp)

    # key isobars (through the stage states) + faint extras
    key = {"P01": P01, "P02": S.P02, "P2": stage.P2, "P3": stage.P3, "P03": Rr.P03}
    if show_relative:
        key.update({"P02rel": Rr.P02_rel, "P03rel": Rr.P03_rel})
    for name, P in key.items():
        T_c = isobar(P)
        m = (T_c >= T_lo) & (T_c <= T_hi)
        if m.any():
            ax.plot(s_grid[m], T_c[m], color="tab:blue", lw=0.9, alpha=0.7)
            i = np.where(m)[0][-1]
            ax.text(s_grid[i], T_c[i], f"{name}={P / 1e5:.2f} bar ", fontsize=7.5,
                    color="tab:blue", va="bottom", ha="right")
    if n_extra_isobars > 0:
        Pmin, Pmax = min(stage.P3, Rr.P03), max(P01, S.P02)
        for P in np.geomspace(Pmin, Pmax, n_extra_isobars + 2)[1:-1]:
            T_c = isobar(P)
            m = (T_c >= T_lo) & (T_c <= T_hi)
            ax.plot(s_grid[m], T_c[m], color="tab:blue", lw=0.5, alpha=0.3, ls="--")

    def line(a, b, **kw):
        ax.plot([xy[a][0], xy[b][0]], [xy[a][1], xy[b][1]], **kw)

    # isentropic paths
    if show_ideal:
        line("01", "3ss", color="gray", ls="--", lw=1.2)
    else:
        line("01", "2s", color="gray", ls="--", lw=1.2)
    line("2", "3s", color="gray", ls="--", lw=1.2)
    # actual static path
    line("01", "2", color="k", lw=2)
    line("2", "3", color="k", lw=2)
    # stagnation path
    line("01", "02", color="tab:red", ls="-.", lw=1.5)
    line("02", "03", color="tab:red", ls="-.", lw=1.5)
    # static -> stagnation links (isentropic, constant s)
    line("2", "02", color="k", ls=":", lw=1)
    line("3", "03", color="k", ls=":", lw=1)
    if show_relative:
        line("2", "02rel", color="tab:green", ls=":", lw=1)
        line("3", "03rel", color="tab:green", ls=":", lw=1)
        line("02rel", "03rel", color="tab:green", ls="-.", lw=1.2)

    # markers + labels
    style = {"stag": dict(marker="s", color="tab:red"),
             "static": dict(marker="o", color="k"),
             "ideal": dict(marker="o", mfc="white", color="gray"),
             "rel": dict(marker="D", color="tab:green")}
    for k, (s_, T_) in xy.items():
        ax.plot(s_, T_, ls="none", ms=6, **style[pts[k][2]])
        ax.annotate(k, (s_, T_), xytext=(6, 5), textcoords="offset points", fontsize=9)

    ax.set_xlim(s_lo, s_hi)
    ax.set_ylim(T_lo, T_hi)
    ax.set_xlabel(r"$s - s_{01}$  [J/(kg K)]")
    ax.set_ylabel("T  [K]")
    ax.set_title(f"Stage T-s diagram   ($\\eta_{{tt}}$={res.eta_tt:.3f},  "
                 f"$\\eta_{{ts}}$={res.eta_ts:.3f},  $\\gamma$={ex['gamma']:.3f})")
    ax.grid(alpha=0.2)

    img = None
    if RETURN_IMAGE:
        fig.set_size_inches(8, 7)
        buf = io.BytesIO()
        fig.savefig(buf, format="png")
        buf.seek(0)
        img = Image.open(buf)

    if not NO_VIS:
        if not PLOT_AT_ONCE:
            plt.show()
        else:
            PLOT_WINDOW.addPlot("Stage T-s Diagram", plt.gcf())
    else:
        plt.close(fig)

    return img

"""
Stage Report
"""

_SKIP_FIELDS = {"model", "design_state", "blade_geometries", "sub_params"}   # cadquery / duplicates

def _clean(o):
    """Recursively convert dataclasses / numpy / nan / inf into strict-JSON types."""
    if dataclasses.is_dataclass(o) and not isinstance(o, type):
        return {f.name: _clean(getattr(o, f.name)) for f in dataclasses.fields(o)
                if f.name not in _SKIP_FIELDS}
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, np.generic):
        return _clean(o.item())
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    if o is None or isinstance(o, (bool, int, str)):
        return o
    return str(o)


def stage_to_dict(stage, res, nondim=True, radial=False,
                  include_profiles=True, extra: Optional[dict] = None) -> dict:
    """Collect everything into one nested, JSON-safe dict.

    nondim : True -> compute nondimensional_params(stage, res); dict -> use as given; False/None -> skip
    radial : True -> compute radial_equilibrium(stage, res) with defaults; dict -> use as given
    include_profiles : keep the full radial-equilibrium arrays (large) in the dict
    """
    ex = res.extras
    inputs = {k: getattr(stage, k) for k in
              ("T01", "P01", "rpm", "alpha2_deg", "beta3_deg", "Y_N", "Y_R", "P2", "P3")}
    inputs["gas_used"] = {"gamma": ex.get("gamma"), "R": ex.get("R"), "cp": ex.get("cp"),
                          "gamma_iterations": ex.get("gamma_iterations")}
    inputs["gas_seed"] = {"gamma": stage.gamma, "R": stage.R, "cp": stage.cp}
    inputs["stator_geometry"] = _clean(stage.stator)
    inputs["rotor_geometry"] = _clean(stage.rotor)

    scalar_names = [f.name for f in dataclasses.fields(res)
                    if f.name not in ("stator_state", "rotor_state", "extras")]
    results = {k: getattr(res, k) for k in scalar_names}
    results["extras"] = dict(ex)

    report = {
        "meta": {"generated": datetime.now().isoformat(timespec="seconds"),
                 "units": "SI (Pa, K, m, kg/s, rad/s, J/kg); angles in deg",
                 "angle_convention": "from axial, + in direction of rotation; beta3 input is a magnitude "
                                     "against rotation; beta2/alpha3 results are signed"},
        "inputs": inputs,
        "results": results,
        "stator_state": res.stator_state,
        "rotor_state": res.rotor_state,
    }

    if extra:
        report["extra"] = extra
    return _clean(report)


def save_stage_json(path, stage, res, indent: int = 2, **kwargs) -> dict:
    """Write the full report to `path` (strict JSON: nan/inf -> null). Returns the dict."""
    report = stage_to_dict(stage, res, **kwargs)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=indent, allow_nan=False)
    return report


# console print rules
_UNIT_RULES = [
    (r"^(alpha|beta)|_deg$", "deg"),
    (r"^M(\d|_|$)", "-"),
    (r"^mdot", "kg/s"),
    (r"^(PR|P_?ref)", "-"),
    (r"^P", "Pa"),
    (r"^T(\d|$)", "K"),
    (r"^(V|W|U|v|w|u)([0-9xt_]|heta|$)", "m/s"),
    (r"^rho", "kg/m^3"),
    (r"^(A\d|area)", "m^2"),
    (r"^(r_|r$|r\d|c$|h$|pitch|blade_spacing|D_ref)", "m"),
    (r"^omega", "rad/s"),
    (r"^rpm|^N_corrected", "rpm"),
    (r"^(work|work_euler)$", "J/kg"),
    (r"^power", "W"),
    (r"^torque", "N m"),
    (r"^(cp|c_p|R(_\d)?$)", "J/kg/K"),
    (r"^mdot_corrected", "kg/s"),
]


def _unit(key: str) -> str:
    for pat, u in _UNIT_RULES:
        if re.search(pat, key):
            return u if u != "-" else ""
    return ""


def _fmt(v) -> str:
    if v is None:
        return "-"
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        return f"{v:.6g}"
    return str(v)


def _print_kv(mapping: dict, indent: int = 2):
    items = [(k, v) for k, v in mapping.items() if not isinstance(v, (dict, list)) and v is not None]
    if not items:
        return
    w = max(len(k) for k, _ in items)
    for k, v in items:
        print(f"{' ' * indent}{k:<{w}}  {_fmt(v):>14}  {_unit(k)}")


def _title(text: str):
    print(f"\n{'=' * 8} {text} {'=' * max(2, 60 - len(text))}")


def _print_table(rows: dict, cols=("root", "mid", "tip"), indent: int = 2):
    keys = list(next(iter(rows.values())).keys())
    w = max(len(k) for k in keys)
    print(f"{' ' * indent}{'':<{w}}  " + "".join(f"{c:>13}" for c in cols))
    for k in keys:
        print(f"{' ' * indent}{k:<{w}}  " + "".join(f"{_fmt(rows[c][k]):>13}" for c in cols)
              + f"  {_unit(k)}")


def print_stage_report(stage, res=None, **kwargs) -> dict:
    """Print everything. `stage` may also be a dict already built by stage_to_dict."""
    rep = stage if isinstance(stage, dict) else stage_to_dict(stage, res, **kwargs)

    inp = rep["inputs"]
    _title("STAGE INPUTS")
    _print_kv(inp)
    print("  gas used (CoolProp / fixed):")
    _print_kv(inp["gas_used"], indent=4)
    _title("STATOR GEOMETRY");  _print_kv(inp["stator_geometry"])
    _title("ROTOR GEOMETRY");   _print_kv(inp["rotor_geometry"])

    r = rep["results"]
    _title("STAGE RESULTS")
    _print_kv(r)
    print("  extras:")
    _print_kv(r["extras"], indent=4)

    _title("STATOR STATE (1 -> 2)");  _print_kv(rep["stator_state"])
    _title("ROTOR STATE (2 -> 3)");   _print_kv(rep["rotor_state"])


    if "extra" in rep:
        _title("EXTRA")
        for name, sec in rep["extra"].items():
            print(f"  {name}")
            if isinstance(sec, dict):
                _print_kv(sec, indent=4)
            else:
                print("    ", sec)
    print()
    return rep