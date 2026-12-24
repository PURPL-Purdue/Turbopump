"""
Printing and plotting of run results. No physics here; the run scripts in
scripts/ call these.
"""
import pathlib
import textwrap

import numpy as np
import matplotlib.pyplot as plt

from heat_transfer import coolant_side
from util import provenance as prov

MM, PA_TO_PSI = 1e3, 1 / 6894.76


def print_contour_dims(d):
    mm = lambda v: v * 1e3
    print("\n--- Contour (sketch dimensions, mm) ---")
    print(f"  Chamber radius Rc              {mm(d['Rc']):8.2f}")
    print(f"  Throat radius Rt               {mm(d['Rt']):8.2f}")
    print(f"  Exit radius Re                 {mm(d['Re']):8.2f}   (eps {d['eps']:.3f})")
    print(f"  Cylinder length                {mm(d['L_cyl']):8.2f}")
    print(f"  Convergent cone half-angle     {d['theta_conv_deg']:8.1f} deg")
    if d.get("R_conv", 0.0) > 0:
        print(f"  Convergent shoulder arc radius {mm(d['R_conv']):8.2f}  (centre {mm(d['Rc']-d['R_conv']):.2f} above axis at x = {mm(d['x0']):.2f})")
    print(f"  Upstream throat arc radius     {mm(d['R_up']):8.2f}  (centre {mm(d['Rt']+d['R_up']):.2f} above axis at throat)")
    print(f"  Downstream throat arc radius   {mm(d['R_dn']):8.2f}  (centre {mm(d['Rt']+d['R_dn']):.2f} above axis at throat)")
    print(f"  Bell                           {d['bell_percent']:8d} % of 15 deg cone length")
    print(f"  Bell initial angle theta_n     {d['theta_n_deg']:8.2f} deg")
    print(f"  Bell exit angle theta_e        {d['theta_e_deg']:8.2f} deg")
    print(f"  Bell length, throat -> exit    {mm(d['L_bell']):8.2f}")
    for k in ("N", "Q", "E"):
        print(f"  Bell point {k} (x, r)            {mm(d[k][0]):8.2f}, {mm(d[k][1]):.2f}")
    print(f"  Injector face -> throat        {mm(d['x_t']):8.2f}")
    print(f"  Injector face -> exit          {mm(d['L_total']):8.2f}")


def throat_index(x, dims):
    return int(np.argmin(np.abs(x - dims["x_t"])))


def print_summary(x, dims, out, jk, T_limit, limit_name):
    """Throat state, hottest wall vs the limit, coolant in -> out."""
    i_t = throat_index(x, dims)
    i_max = int(np.nanargmax(out["T_wg"]))
    psi = PA_TO_PSI
    if jk.hg_margin != 1.0:
        print(f"  ** Gas-side h_g margin: {jk.hg_margin:.2f}x Bartz **")
    if jk.rough_gnielinski and jk.hl_name == "gnielinski" and jk.eps_rough > 0:
        print(f"  ** Gnielinski using rough Darcy xi (Colebrook, eps={jk.eps_rough*MM:.3f} mm) "
              f"- optimistic; Stimpson (2016) warns rough-Gnielinski overpredicts AM Nu **")
    print(f"  Throat (x = {x[i_t]*MM:.1f} mm):")
    print(f"    T_wg {out['T_wg'][i_t]:6.0f} K   T_wl {out['T_wl'][i_t]:6.0f} K   T_l {out['T_l'][i_t]:6.0f} K")
    print(f"    q    {out['q'][i_t]/1e6:6.1f} MW/m2   h_g {out['h_g'][i_t]/1e3:5.1f}   "
          f"h_l {out['h_l'][i_t]/1e3:5.1f} kW/m2K")
    print(f"    v_l  {out['v_l'][i_t]:6.1f} m/s   Re {out['Re_l'][i_t]:8.0f}")
    if jk.fins and not getattr(jk, "conduction_2d", False):
        print(f"    fins phi {out['phi'][i_t]:5.2f}   eta {out['eta_fin'][i_t]:5.3f}   "
              f"h_l phi {out['h_l'][i_t]*out['phi'][i_t]/1e3:5.1f} kW/m2K")
    if "T_wg_rib" in out:
        if not jk.fins:
            print("  ** fin_conduction: false has no effect with conduction_2d on: the 2D solve always "
                  "includes the lands **")
        i_dr = int(np.nanargmax(out["dT_rib"]))
        print(f"    2D solid: T_wg ch {out['T_wg_ch'][i_t]:.0f} K, rib {out['T_wg_rib'][i_t]:.0f} K "
              f"(dT_rib {out['dT_rib'][i_t]:+.1f} K), T_flr_avg {out['T_wl_floor_avg'][i_t]:.0f} K, "
              f"split {100*out['frac_floor'][i_t]:.0f}/{100*out['frac_side'][i_t]:.0f}/"
              f"{100*out['frac_roof'][i_t]:.0f}% (flr/side/roof)")
        print(f"    2D h_l by face {out['h_floor'][i_t]/1e3:.1f}/{out['h_side'][i_t]/1e3:.1f}/"
              f"{out['h_roof'][i_t]/1e3:.1f} kW/m2K (flr/side/roof, each at its own wall temperature)")
        print(f"  2D peak dT_rib {out['dT_rib'][i_dr]:+.1f} K at x = {x[i_dr]*MM:.1f} mm "
              f"(ch {out['T_wg_ch'][i_dr]:.0f} -> rib {out['T_wg_rib'][i_dr]:.0f} K), "
              f"max T_jacket {np.nanmax(out['T_jacket_max']):.0f} K")
    # 0.5 K slack so a channel-solver run that sits exactly on its target (to the
    # root-finder's tolerance) doesn't read as EXCEEDED. Display only.
    print(f"  Max T_wg {out['T_wg'][i_max]:.0f} K at x = {x[i_max]*MM:.1f} mm, {limit_name} "
          f"{T_limit:.0f} K -> " + ("OK" if out["T_wg"][i_max] <= T_limit + 0.5 else "EXCEEDED"))
    print(f"  Coolant in {jk.T_l_in:.0f} K / {jk.p_l_in*psi:.0f} psi -> out {out['T_l_out']:.0f} K / "
          f"{out['p_l_out']*psi:.0f} psi   (dT {out['T_l_out'] - jk.T_l_in:.0f} K, "
          f"dp {(jk.p_l_in - out['p_l_out'])*psi:.0f} psi)")


def print_checks(out, jk, cfg):
    """Validity warnings: correlation Re range, property table range, injection pressure."""
    fluid = jk.fluid
    Re_lo, Re_min = np.nanmin(out["Re_l"]), coolant_side.Re_min(jk.hl_name)
    print(f"  Re range {Re_lo:.0f} - {np.nanmax(out['Re_l']):.0f}"
          + (f"   ** below {Re_min:,.0f}: {jk.hl_name} out of range **" if Re_lo < Re_min else ""))
    n_lam = int(np.sum(out["Re_l"] <= coolant_side.RE_LAM))
    n_tr = int(np.sum((out["Re_l"] > coolant_side.RE_LAM) & (out["Re_l"] < coolant_side.RE_TURB)))
    if n_lam or n_tr:
        print(f"  {n_tr} stations in transition (Re {coolant_side.RE_LAM:.0f}-{coolant_side.RE_TURB:.0f}), "
              f"{n_lam} laminar; entrance effects {'on' if jk.entrance else 'off'}")
    T_wl_min, T_wl_max = np.nanmin(out["T_wl"]), np.nanmax(out["T_wl"])
    T_l_min, T_l_max = np.nanmin(out["T_l"]), out["T_l_out"]
    if T_wl_max > fluid.T_MAX:
        print(f"  ** T_wl reaches {T_wl_max:.0f} K, above the {fluid.NAME} property table "
              f"({fluid.T_MAX:.0f} K; {fluid.LIMIT_NOTE}) - wall-side properties clamped **")
    if T_l_max > fluid.T_MAX:
        print(f"  ** coolant bulk reaches {T_l_max:.0f} K, above the {fluid.NAME} "
              f"property table ({fluid.LIMIT_NOTE}) **")
    valid_ranges = getattr(fluid, "VALID_RANGES", None)
    if valid_ranges:
        t_eos_max = getattr(fluid, "T_EOS_DATA_MAX", None)
        for label, t_lo, t_hi in (("coolant bulk", T_l_min, T_l_max),
                                  ("T_wl", T_wl_min, T_wl_max)):
            extrap = [f"{p} ({lo:.0f}-{hi:.0f} K)"
                      for p, (lo, hi) in valid_ranges.items()
                      if t_lo < lo or t_hi > hi]
            if extrap:
                note = (f"; >{t_eos_max:.0f} K has no experimental EOS data"
                        if (t_eos_max is not None and t_hi > t_eos_max) else "")
                print(f"  ** {label} ({t_lo:.0f}-{t_hi:.0f} K) enters {fluid.NAME} extrapolated "
                      f"range for: {', '.join(extrap)}{note} **")
    if jk.hl_name == "gnielinski":
        Pr_b = np.array([fluid.mu(T) * fluid.cp(T) / fluid.k(T) for T in out["T_l"]])
        Pr_w = np.array([fluid.mu(T) * fluid.cp(T) / fluid.k(T) for T in out["T_wl"]])
        ratio = Pr_b / Pr_w
        r_lo, r_hi = float(np.nanmin(ratio)), float(np.nanmax(ratio))
        if r_lo < 0.1 or r_hi > 10.0:
            print(f"  ** Pr/Pr_w spans {r_lo:.2f} - {r_hi:.2f}, outside VDI G1 Eq. 40 "
                  f"liquid wall-correction range (0.1 - 10) **")
    elif jk.hl_name == "krasnoshchekov":
        rho_ratio = np.array([fluid.rho(Tw) / fluid.rho(Tb)
                              for Tb, Tw in zip(out["T_l"], out["T_wl"])])
        rr_lo = float(np.nanmin(rho_ratio))
        if rr_lo < 0.09:
            print(f"  ** rho_w/rho_b drops to {rr_lo:.3f}, below Krasnoshchekov et al. "
                  f"(1967) fitted range (0.09 - 1.0) **")
        T_pc = fluid.T_pc()
        tw_lo, tw_hi = T_wl_min / T_pc, T_wl_max / T_pc
        if tw_lo < 0.9 or tw_hi > 2.5:
            print(f"  ** T_wl/T_pc spans {tw_lo:.2f} - {tw_hi:.2f}, outside Krasnoshchekov et al. "
                  f"(1967) fitted range (0.9 - 2.5) **")
        q_max = float(np.nanmax(out["q"]))
        if q_max > 2.6e6:
            print(f"  ** peak heat flux {q_max/1e6:.1f} MW/m2 exceeds Krasnoshchekov et al. "
                  f"(1967) tested range (0.046 - 2.6 MW/m2) **")
    p_out_mpa = out["p_l_out"] * 1e-6
    p_crit_mpa = getattr(fluid, "P_CRIT_MPA", None)
    p_min_mpa = getattr(fluid, "P_MIN_MPA", None)
    if p_crit_mpa is not None and p_out_mpa < p_crit_mpa:
        print(f"  ** coolant leaves at {out['p_l_out']*PA_TO_PSI:.0f} psi ({p_out_mpa:.2f} MPa), "
              f"below critical pressure ({p_crit_mpa:.3f} MPa / {p_crit_mpa*1e6*PA_TO_PSI:.0f} psi): "
              f"jacket goes subcritical near outlet **")
    elif p_min_mpa is not None and p_out_mpa < p_min_mpa:
        print(f"  ** coolant leaves at {out['p_l_out']*PA_TO_PSI:.0f} psi ({p_out_mpa:.2f} MPa), "
              f"below the {fluid.NAME} property table range ({p_min_mpa:.1f} MPa) **")
    if out["p_l_out"] < cfg.p0_Pa:
        print(f"  ** coolant leaves at {out['p_l_out']*PA_TO_PSI:.0f} psi, below chamber "
              f"pressure ({cfg.p0_psi:.0f} psi): it can't be injected **")
    T_mat_lo = getattr(jk.k_w, "T_min", None)
    T_mat_hi = getattr(jk.k_w, "T_max", None)
    if T_mat_lo is not None and T_mat_hi is not None:
        mat = getattr(jk, "wall_material", getattr(jk.k_w, "name", "wall"))
        T_wall_hi = float(np.nanmax(out["T_wg"]))
        T_wall_lo = float(np.nanmin(0.5 * (out["T_wl"] + out["T_l"]))) if jk.fins else float(T_wl_min)
        if T_wall_hi > T_mat_hi:
            print(f"  ** T_wg reaches {T_wall_hi:.0f} K, above {mat} k(T) table "
                  f"({T_mat_lo:.0f}-{T_mat_hi:.0f} K) - k_w clamped at {jk.k_w_at(T_mat_hi):.1f} W/m-K **")
        if T_wall_lo < T_mat_lo:
            print(f"  ** wall/fin temperature drops to {T_wall_lo:.0f} K, below {mat} k(T) table "
                  f"({T_mat_lo:.0f}-{T_mat_hi:.0f} K) - k_w clamped at {jk.k_w_at(T_mat_lo):.1f} W/m-K **")
    if "q_balance_err" in out:
        q_bal_max = float(np.nanmax(out["q_balance_err"]))
        if q_bal_max > 1e-10:
            print(f"  ** 2D conduction energy imbalance up to {q_bal_max:.2e} (> 1e-10) **")
        h_err = float(np.nanmax(out["h_l_err"]))
        if h_err > 1e-5:
            print(f"  ** 2D coolant h_l not converged: up to {100*h_err:.2g}% off at "
                  f"{int(np.sum(out['h_l_err'] > 1e-5))} stations **")


def design_checks(x, dims, chan, out, jk, cfg, T_wg_limit, T_wg_name, T_wl_limit, land_min):
    """Every limit the design has to meet: value, limit, margin, where. Plain dicts (JSON-able)
    so saved cases can be compared. Limits come from regen.yaml and the coolant module;
    nothing new is computed here."""
    i_t = throat_index(x, dims)
    psi = PA_TO_PSI

    def at(i):
        return f"x {x[i]*MM:.0f} mm" + (" (throat)" if abs(i - i_t) <= 1 else "")

    rows = []

    def add(name, value, unit, op=None, limit=None, where="", fmt=".0f"):
        margin = None if limit is None else (limit - value if op == "<=" else value - limit)
        rows.append(dict(name=name, value=float(value), unit=unit, op=op,
                         limit=None if limit is None else float(limit),
                         margin=None if margin is None else float(margin), where=where, fmt=fmt))

    i = int(np.nanargmax(out["T_wg"]))
    add(f"T_wg max ({T_wg_name})", out["T_wg"][i], "K", "<=", T_wg_limit, at(i))
    i = int(np.nanargmax(out["T_wl"]))
    add("T_wl max (coking)", out["T_wl"][i], "K", *(("<=", T_wl_limit) if T_wl_limit else (None, None)), at(i))
    p_crit = getattr(jk.fluid, "P_CRIT_MPA", None)
    if p_crit is not None:
        add("p_out above critical", out["p_l_out"] * psi, "psi", ">=", p_crit * 1e6 * psi, "injector end")
    add("p_out above chamber p0", out["p_l_out"] * psi, "psi", ">=", cfg.p0_psi,
        "no injector dp included")
    i = int(np.argmin(chan["land"]))
    add("land min", chan["land"][i] * MM, "mm", ">=", land_min * MM, at(i), fmt=".2f")
    add("coolant dp", (jk.p_l_in - out["p_l_out"]) * psi, "psi")
    add("coolant T_out", out["T_l_out"], "K")
    return rows


def check_ok(r):
    """True / False against the limit, None for an info row."""
    if r is None or r["margin"] is None:
        return None
    # 0.5 K slack: a channel-solver run sitting on its target to solver tolerance reads OK
    return r["margin"] >= (-0.5 if r["unit"] == "K" else -1e-9)


def check_text(r):
    """(value, margin) as text, e.g. ('788 K', '-38')."""
    if r is None:
        return "-", ""
    v = f"{r['value']:{r['fmt']}} {r['unit']}"
    if r["margin"] is None:
        return v, ""
    m = float(f"{r['margin']:{r['fmt']}}") + 0.0        # no "-0" for a margin that rounds to zero
    return v, f"{m:+{r['fmt']}}"


def limit_text(r):
    return "" if r is None or r["limit"] is None else f"{r['op']} {r['limit']:{r['fmt']}} {r['unit']}"


def print_design_check(columns):
    """One table, every limit. columns: [(label, rows), ...], one column per run."""
    print("\n--- Design check ---   (margin = how far inside the limit; negative = over)")
    names = list(dict.fromkeys(r["name"] for _, rows in columns for r in rows))
    by = [{r["name"]: r for r in rows} for _, rows in columns]
    col = lambda label: f"{label[:12]:>12s} {'margin':>6s}     "          # 24 chars, as a cell
    print(f"  {'check':26s} {'limit':>13s}  " + "  ".join(col(lab) for lab, _ in columns) + "   where")
    for nm in names:
        rs = [b.get(nm) for b in by]
        first = next(r for r in rs if r is not None)
        lims = list(dict.fromkeys(limit_text(r) for r in rs if r is not None))
        cells = []
        for r in rs:
            v, m = check_text(r)
            ok = check_ok(r)
            cells.append(f"{v:>12s} {m:>6s} " + ("" if ok is None else ("  ok" if ok else "FAIL")).rjust(4))
        print(f"  {nm:26s} {' / '.join(lims):>13s}  " + "  ".join(cells) + f"   {rs[-1]['where'] if rs[-1] else first['where']}")


def print_station_table(x, r, dims, chan, gas, out, status=None, spacing=0.010):
    """Every ~10 mm plus the throat and the exit. status marks clamped heights (channel solver)."""
    i_t = throat_index(x, dims)
    two_d = "T_wg_rib" in out                       # channel-centre / land-centre T_wg instead of fin columns
    fins = not two_d and not np.all(out["phi"] == 1)   # fin columns only when fins are on
    if two_d:
        print("\n  2D conduction: T_wg and T_wl are the hottest point of the section; T_ch / T_land are "
              "T_wg at the channel / land centre")
    print("\n   x[mm]   r[mm]   w[mm]   h[mm]  land[mm]  T_r[K]  T_wg[K]  T_wl[K]  T_l[K]  q[MW/m2]"
          "  h_g[kW/m2K]  h_l[kW/m2K]" + ("   phi    eta" if fins else "") + ("  T_ch[K]  T_land[K]" if two_d else "") + "  v_l[m/s]  p_l[psi]")
    step = max(1, int(round(spacing / np.mean(np.diff(x)))))
    for i in sorted(set(range(0, len(x), step)) | {i_t, len(x) - 1}):
        tag = " <- throat" if i == i_t else (
            f"  ({status[i]})" if status is not None and status[i] != "ok" else "")
        print(f"  {x[i]*MM:6.1f}  {r[i]*MM:6.2f}  {chan['w'][i]*MM:6.3f}  {chan['h'][i]*MM:6.3f}"
              f"   {chan['land'][i]*MM:6.2f}   {gas['T_r'][i]:6.0f}   {out['T_wg'][i]:6.0f}"
              f"   {out['T_wl'][i]:6.0f}  {out['T_l'][i]:6.0f}    {out['q'][i]/1e6:5.1f}"
              f"       {out['h_g'][i]/1e3:6.2f}       {out['h_l'][i]/1e3:6.1f}"
              + (f"  {out['phi'][i]:5.2f}  {out['eta_fin'][i]:5.3f}" if fins else "")
              + (f"   {out['T_wg_ch'][i]:6.0f}     {out['T_wg_rib'][i]:6.0f}" if two_d else "")
              + f"     {out['v_l'][i]:5.1f}    {out['p_l'][i]*PA_TO_PSI:6.0f}{tag}")


CASE_STYLES = ["-", "--", ":", "-.", (0, (6, 2, 1, 2, 1, 2))]          # one line style per run when comparing


def plot_series(runs, title):
    """Contour, channel, temperatures, heat flux, h_g / h_l, coolant pressure vs x.
    runs: list of design.run.series() dicts. One run: as always. Several: same colours
    per quantity, one line style per run (legend in the top panel). A 2D conduction run
    adds T_wg at the channel and land centres; its T_wg line is the hottest point."""
    fig, ax = plt.subplots(6, 1, sharex=True, figsize=(11, 14))
    many = len(runs) > 1
    lim_T, lim_Twl, lim_p = set(), set(), set()
    land_labelled = False
    for k, s in enumerate(runs):
        ls = CASE_STYLES[k % len(CASE_STYLES)]
        lab = (lambda t: t) if k == 0 else (lambda t: None)   # quantity names in the legend once
        xm = s["x"] * MM
        ax[0].plot(xm, s["r"] * MM, "k", ls=ls, label=s["label"] if many else None)
        ax[1].plot(xm, s["h"] * MM, "C0", ls=ls, label=lab("h (height)"))
        ax[1].plot(xm, s["w"] * MM, "C1", ls=ls, label=lab("w (width)"))
        ax[2].plot(xm, s["T_wg"], "C0", ls=ls, label=lab("T_wg (gas-side wall)"))
        if s.get("T_wg_rib") is not None:
            ax[2].plot(xm, s["T_wg_ch"], "C4", ls=ls, lw=1, label=None if land_labelled else "T_wg channel centre (2D)")
            ax[2].plot(xm, s["T_wg_rib"], "C3", ls=ls, lw=1, label=None if land_labelled else "T_wg land centre (2D)")
            land_labelled = True
        ax[2].plot(xm, s["T_wl"], "C1", ls=ls, label=lab("T_wl (coolant-side wall)"))
        ax[2].plot(xm, s["T_l"], "C2", ls=ls, label=lab("T_l (coolant bulk)"))
        ax[3].plot(xm, s["q"] / 1e6, "C0", ls=ls)
        ax[4].plot(xm, s["h_g"] / 1e3, "C0", ls=ls, label=lab("h_g"))
        ax[4].plot(xm, s["h_l"] / 1e3, "C1", ls=ls, label=lab("h_l"))
        if not np.all(s["phi"] == 1):
            ax[4].plot(xm, s["h_l"] * s["phi"] / 1e3, "C2", ls=ls, label=lab("h_l·phi (with fins)"))
        ax[5].plot(xm, s["p_l"] * PA_TO_PSI, "C0", ls=ls, label=lab("p_l"))
        lim_T.add((s["T_limit"], s["limit_name"]))
        if s["T_wl_limit"]:
            lim_Twl.add(s["T_wl_limit"])
        if s["p_crit_Pa"]:
            lim_p.add(s["p_crit_Pa"])
    dash = (0, (8, 4))
    for T, name in sorted(lim_T):
        ax[2].axhline(T, color="C0", ls=dash, lw=0.8, label=f"T_wg {name} {T:.0f} K")
    for T in sorted(lim_Twl):
        ax[2].axhline(T, color="C1", ls=dash, lw=0.8, label=f"T_wl limit {T:.0f} K")
    for p in sorted(lim_p):
        ax[5].axhline(p * PA_TO_PSI, color="r", ls=dash, lw=0.8, label=f"critical p {p*PA_TO_PSI:.0f} psi")
    ax[0].set_ylabel("r [mm]"); ax[0].set_ylim(0, 1.1 * max(np.max(s["r"]) for s in runs) * MM)
    ax[1].set_ylabel("channel [mm]"); ax[2].set_ylabel("T [K]"); ax[3].set_ylabel("q [MW/m²]")
    ax[4].set_ylabel("h [kW/m²K]"); ax[5].set_ylabel("p_l [psi]")
    ax[5].set_xlabel("x from injector face [mm]")
    for a in ax:
        for x_t in sorted({s["x_t"] for s in runs}):
            a.axvline(x_t * MM, color="k", ls=":", lw=0.8)
        a.grid(alpha=0.3)
        if a.get_legend_handles_labels()[0]:                  # legend outside, right of the plot
            a.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1), borderaxespad=0)
    fig.suptitle("\n".join(textwrap.wrap(title, 120)), fontsize=10)    # long titles wrap, not clip
    plt.tight_layout(rect=(0, 0.015, 1, 1)); prov.stamp_figure(fig)
    return fig


def save_figure(fig, path):
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=120)
    prov.record(path)
    print(f"  Plot saved to {path}")


def show():
    plt.show()


def p_crit_Pa(jk):
    """Coolant critical pressure from its property module, or None if it doesn't give one."""
    p = getattr(jk.fluid, "P_CRIT_MPA", None)
    return None if p is None else p * 1e6
