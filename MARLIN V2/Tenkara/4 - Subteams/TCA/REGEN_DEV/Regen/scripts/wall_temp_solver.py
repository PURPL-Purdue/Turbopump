"""
Wall temperature solver (analysis): give the channels, get the wall and coolant
temperatures and the coolant pressure along the jacket. Heister 6.5.2, forward.

Channels come from regen.yaml, wall_temp_solver section:
    geometry_file: null   constant N, w, h from the same section
    geometry_file: path   N, w(x), h(x) from a channel geometry file, e.g.
                          output/channel_geometry.csv from scripts/channel_solver.py,
                          or a copy of it with edited heights. It has to match
                          the current contour (checked).

Use it for any geometry the channel solver didn't produce directly: rounded or
smoothed heights, printer limits, roughness or inlet-temperature what-ifs.
The run itself is design/run.py (solve(cfg, "wall")), shared with the design app (app.py).

Writes to output/:
    gas_bc_fluent.csv      converged 1D h_g(x), T_r(x) at (x, 0, r), Fluent CSV profile
    gas_bc_bartz.csv       wall-T-independent Bartz h_ref(x), T_inf(x), T_r(x) at (x, 0, r)
    wall_temp_solver.png   the plot
    inputs_used.yaml       what made it

Run:  python scripts/wall_temp_solver.py
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from design.run import solve, write_files, series
from util import config as c
from util import provenance as prov
from util import report as rep


def run(cfg=None):
    cfg = cfg or c.CFG
    res = solve(cfg, "wall")
    ei, jk, chan, out = res.ei, res.jk, res.chan, res.out
    rep.print_contour_dims(res.dims)
    mm = 1e3
    print(f"\n--- Channels ({res.source}) ---\n  N = {res.N}, w {chan['w'].min()*mm:.3f}-{chan['w'].max()*mm:.3f} mm, "
          f"h {chan['h'].min()*mm:.3f}-{chan['h'].max()*mm:.3f} mm, t_w = {jk.t_w*mm:.2f} mm, "
          f"land {chan['land'].min()*mm:.2f}-{chan['land'].max()*mm:.2f} mm, "
          f"mdot/channel = {res.mdot_chan*1e3:.1f} g/s\n  {jk.fluid.NAME} coolant, h_l: {jk.hl_name}, fins {'on' if jk.fins else 'off'}")

    out_dir = c.ROOT / "output"
    print()
    write_files(res, out_dir, geometry=False)

    print(f"\n=============== WALL TEMPERATURES ({jk.fluid.NAME}, O/F {ei.OF}) ===============")
    rep.print_summary(res.x, res.dims, out, jk, res.T_limit, "allowable")
    rep.print_checks(out, jk, ei)
    rep.print_station_table(res.x, res.r, res.dims, chan, res.gas, out)
    rep.print_design_check([("value", res.rows)])
    print()
    fig = rep.plot_series([series(res, "")], res.title)
    rep.save_figure(fig, out_dir / "wall_temp_solver.png")
    prov.write_inputs_used(out_dir)
    rep.show()
    return out


if __name__ == "__main__":
    run()
