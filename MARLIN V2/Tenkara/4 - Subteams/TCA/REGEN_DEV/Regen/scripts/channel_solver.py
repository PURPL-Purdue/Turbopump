"""
Channel solver (design): give the channel width and a target gas-side wall
temperature, get the channel height h(x). Heister 6.5.2 run inverse; the method
is in jacket/sizing.py. The result is then run through the standard march, so
every temperature and pressure reported comes from the forward procedure.

Inputs: regen.yaml, channel_solver section. The run itself is design/run.py
(solve(cfg, "channel")), shared with the design app (app.py).
Writes to output/:
    channel_geometry.csv   always: N, w(x), h(x) on this wall. Input for
                           scripts/wall_temp_solver.py (geometry_file).
    gas_bc_fluent.csv      always: converged 1D h_g(x), T_r(x) at (x, 0, r), Fluent CSV profile
    gas_bc_bartz.csv       always: wall-T-independent Bartz h_ref(x), T_inf(x), T_r(x) at (x, 0, r)
    contour.dxf            if write_dxf: wall, channel floor, channel top, outer jacket for NX
    channel_solver.png     the plot
    inputs_used.yaml       what made all of the above

Run:  python scripts/channel_solver.py
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

import numpy as np

from design.run import solve, write_files, series
from util import config as c
from util import provenance as prov
from util import report as rep


def run(cfg=None):
    cfg = cfg or c.CFG
    res = solve(cfg, "channel")
    ei, jk, x, chan, out, status = res.ei, res.jk, res.x, res.chan, res.out, res.status
    cs = cfg["channel_solver"]
    rep.print_contour_dims(res.dims)

    out_dir = c.ROOT / "output"
    print()
    write_files(res, out_dir, geometry=True, dxf=bool(cs.get("write_dxf")))

    mm = 1e3
    i_t = rep.throat_index(x, res.dims)
    print(f"\n=============== CHANNEL SIZING ({jk.fluid.NAME}, O/F {ei.OF}) ===============")
    print(f"  Engine Isp {res.eng['Isp']:.1f} s")
    print(f"  Thrust {res.eng['F_N']:.1f} N ({res.eng['F_lbf']:.1f} lbf)")
    print(f"  {res.N} channels x {cs['w_chan_mm']:.2f} mm wide, t_w {jk.t_w*mm:.2f} mm, "
          f"target T_wg {res.T_limit:.0f} K, h search {cs['h_min_mm']:.2f}-{cs['h_max_mm']:.2f} mm, "
          f"h_l: {jk.hl_name}, fins {'on' if jk.fins else 'off'}")
    print(f"  h {np.min(chan['h'])*mm:.3f} - {np.max(chan['h'])*mm:.3f} mm   "
          f"(throat {chan['h'][i_t]*mm:.3f} mm), land {chan['land'].min()*mm:.2f} - "
          f"{chan['land'].max()*mm:.2f} mm")
    rep.print_summary(x, res.dims, out, jk, res.T_limit, "target")
    n_lo, n_hi, n_diff = np.sum(status == "h_min"), np.sum(status == "h_max"), np.sum(status == "dh_ds")
    if n_lo:
        print(f"  ** {n_lo} stations at h_min: target not reachable there, T_wg runs hot **")
    n_best = np.sum(status == "best")
    if n_best:
        print(f"  ** {n_best} stations at the coolest height (peak of h_l*phi): target not "
              f"reachable there, T_wg runs hot **")
    if n_diff:
        print(f"  {n_diff} stations limited by diffuser slope (max_expand_deg {cs.get('max_expand_deg'):.1f} deg)")
    if n_hi:
        print(f"  {n_hi} stations at h_max: cooler than the target even at max height")
    rep.print_checks(out, jk, ei)
    rep.print_station_table(x, res.r, res.dims, chan, res.gas, out, status)
    rep.print_design_check([("value", res.rows)])
    print()
    fig = rep.plot_series([series(res, "")], res.title)
    rep.save_figure(fig, out_dir / "channel_solver.png")
    prov.write_inputs_used(out_dir)
    rep.show()
    return res.chan["h"], status, out


if __name__ == "__main__":
    run()
