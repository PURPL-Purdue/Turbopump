"""
One solver run from a config dict (the layout of regen.yaml). The two scripts in
scripts/ and the design app (app.py) all go through solve(), so they can't drift.

    mode "channel"   channel solver: w and a target T_wg -> h(x)   (scripts/channel_solver.py)
    mode "wall"      wall temp solver: given channels -> T, p        (scripts/wall_temp_solver.py)

No physics here: it only calls engine/, jacket/ and heat_transfer/ the way the
scripts always have, and nothing is printed or written.
"""
import pathlib
from dataclasses import dataclass, field

import numpy as np

from engine import engine_inputs
from jacket import jacket_inputs
from jacket.geometry import channel_geometry, channels_from_land, read_channel_geometry
from jacket.march import build_case, march
from jacket.sizing import size_heights
from util import config as c
from util import export
from util import report as rep

MODES = {"channel": "Channel solver (size h for a target T_wg)",
         "wall": "Wall temp solver (analyse given channels)"}
MM = 1e3


@dataclass
class Result:
    mode: str
    cfg: dict                 # the config dict that made it
    ei: object                # engine inputs (engine_inputs.from_config)
    ji: object                # jacket inputs (jacket_inputs.from_config)
    eng: dict
    x: np.ndarray
    r: np.ndarray
    dims: dict
    gas: dict
    chan: dict
    out: dict
    N: int
    mdot_chan: float
    T_limit: float            # T_wg limit the run is judged against
    limit_name: str           # "target" or "allowable"
    title: str
    source: str = ""          # where the channels came from (wall mode)
    status: np.ndarray = None # per-station sizing status (channel mode)
    rows: list = field(default_factory=list)   # design check (util/report.design_checks)

    @property
    def jk(self):
        return self.ji.JACKET


def _wall_channels(cfg, x, r):
    sec = cfg["wall_temp_solver"]
    if sec.get("geometry_file"):
        path = pathlib.Path(sec["geometry_file"])
        if not path.is_absolute():
            path = c.ROOT / path
        if not path.exists():
            raise FileNotFoundError(
                f"no channel geometry file {sec['geometry_file']}. Run scripts/channel_solver.py first "
                f"(it writes output/channel_geometry.csv), or point wall_temp_solver.geometry_file at a "
                f"saved case, e.g. cases/baseline/channel_geometry.csv")
        N, w, h = read_channel_geometry(path, x, r)
        return N, w, h, f"from {sec['geometry_file']}"
    return (int(sec["N_channels"]), sec["w_chan_mm"] * 1e-3, sec["h_chan_mm"] * 1e-3,
            "constant, from regen.yaml")


def solve(cfg, mode):
    """Run one case. cfg: full config dict. mode: 'channel' or 'wall'."""
    if mode not in MODES:
        raise ValueError(f"mode must be one of {list(MODES)}, got {mode!r}")
    ei = engine_inputs.from_config(cfg)
    ji = jacket_inputs.from_config(cfg)
    jk = ji.JACKET
    eng, x, r, dims, gas = build_case(ei, jk, ji.m_stations)        # step 1

    if mode == "channel":
        cs = cfg["channel_solver"]
        w = cs["w_chan_mm"] * 1e-3
        T_target = cs["T_wg_target_K"] or ji.T_wg_allow
        N = cs["N_channels"] or channels_from_land(eng["Rt"], w, jk.t_w, ji.land_min)   # step 2
        mdot_chan = eng["m_dot_fuel"] / N                                 # Eq. 6.31
        h, status = size_heights(x, r, gas, N, mdot_chan, w, T_target,
                                 cs["h_min_mm"] * 1e-3, cs["h_max_mm"] * 1e-3, jk,
                                 max_expand_deg=cs.get("max_expand_deg"))
        chan = channel_geometry(x, r, N, w, h, jk.t_w)
        out = march(x, r, gas, chan, mdot_chan, jk)                       # standard procedure
        res = Result(mode, cfg, ei, ji, eng, x, r, dims, gas, chan, out, N, mdot_chan,
                     T_target, "target",
                     f"Channel sizing - {N} ch, w {w*MM:.2f} mm, T_wg target {T_target:.0f} K",
                     status=status)
    else:
        N, w, h, source = _wall_channels(cfg, x, r)
        chan = channel_geometry(x, r, N, w, h, jk.t_w)
        mdot_chan = eng["m_dot_fuel"] / N                                 # step 2, Eq. 6.31
        out = march(x, r, gas, chan, mdot_chan, jk)                       # steps 3-11
        res = Result(mode, cfg, ei, ji, eng, x, r, dims, gas, chan, out, N, mdot_chan,
                     ji.T_wg_allow, "allowable",
                     f"Wall temperatures ({jk.fluid.NAME}, O/F {ei.OF}) - {N} ch, channels {source}, "
                     f"t_w {jk.t_w*MM:.2f} mm, " + ("counterflow" if jk.counterflow else "coflow"),
                     source=source)
    res.rows = rep.design_checks(x, dims, chan, out, jk, ei, res.T_limit, res.limit_name,
                                 ji.T_wl_allow, ji.land_min)
    return res


def write_files(res, out_dir, geometry=True, dxf=False):
    """The hand-off files: channel geometry (optional), both Fluent hot-wall profiles,
    and the NX DXFs (optional). Provenance stamps come from util/provenance."""
    out_dir = pathlib.Path(out_dir)
    x, r, gas, chan, jk = res.x, res.r, res.gas, res.chan, res.jk
    if geometry:
        export.write_channel_geometry(out_dir / "channel_geometry.csv", x, r, res.N, chan)
    export.write_gas_bc_fluent(out_dir / "gas_bc_fluent.csv", x, r, gas, res.out)
    export.write_gas_bc_bartz_fluent(out_dir / "gas_bc_bartz.csv", x, r, gas,
                                     hg_margin=jk.hg_margin)
    if dxf:
        nx_dir = out_dir / "nx_dxf"
        nx_dir.mkdir(parents=True, exist_ok=True)
        export.write_contour_dxf(nx_dir / "contour.dxf", res.dims, t_w=jk.t_w, x=x, r=r,
                                 h=chan["h"], t_jacket=res.ji.t_jacket)
        export.write_channel_section_dxf(nx_dir / "channel_section.dxf", res.dims,
                                         t_w=jk.t_w, w=float(chan["w"][0]), h=chan["h"], N=res.N)


# Arrays a plot / comparison needs; also what a saved case keeps in result.npz.
SERIES_KEYS = ("T_wg", "T_wl", "T_l", "q", "h_g", "h_l", "phi", "eta_fin", "v_l", "p_l", "Re_l")
SERIES_KEYS_2D = ("T_wg_ch", "T_wg_rib")        # only there with jacket.conduction_2d on


def series(res, label):
    """Plain dict of arrays + a few scalars: enough to plot or compare a run."""
    s = dict(label=label, x=res.x, r=res.r, x_t=float(res.dims["x_t"]),
             w=res.chan["w"], h=res.chan["h"], land=res.chan["land"],
             T_r=res.gas["T_r"], T_limit=float(res.T_limit), limit_name=res.limit_name,
             T_wl_limit=res.ji.T_wl_allow, p_crit_Pa=rep.p_crit_Pa(res.jk),
             status=res.status, title=res.title)
    for k in SERIES_KEYS:
        s[k] = np.asarray(res.out[k])
    for k in SERIES_KEYS_2D:
        if k in res.out:
            s[k] = np.asarray(res.out[k])
    return s
