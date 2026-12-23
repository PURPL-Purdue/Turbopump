"""
Jacket design inputs shared by both jacket solvers, read from regen.yaml
(jacket section, plus contour.stations). Step 1 of Heister 6.5.2.

JACKET is what the physics (jacket/march.py, jacket/sizing.py) takes. Channel
count / width / height are per solver (wall_temp_solver and channel_solver
sections of regen.yaml), read by the scripts in scripts/.

from_config(cfg) builds the same names from any config dict (the design app
uses it). Importing this module builds them from regen.yaml, as before.
"""
from types import SimpleNamespace

import coolant
import materials
from heat_transfer import coolant_side
from jacket.march import Jacket
from util import config as c
from engine.engine_inputs import PSI_TO_PA


def from_config(cfg):
    """Jacket inputs from a full config dict (same layout as regen.yaml)."""
    _j = cfg["jacket"]
    n = SimpleNamespace()

    # --- system design ---
    n.counterflow  = bool(_j["counterflow"])
    n.m_stations   = int(cfg["contour"]["stations"])

    # --- coolant inlet (fuel, all of it through the jacket - Eq. 6.31) ---
    n.p_l_in       = _j["p_l_in_psi"] * PSI_TO_PA    # Pa
    n.T_l_in       = _j["T_l_in_K"]                  # K

    # --- hot-gas wall ---
    n.t_w          = _j["t_w_mm"] * 1e-3             # m
    n.t_jacket     = float(_j.get("t_jacket_mm", 0.0)) * 1e-3  # m  outer closeout thickness (CAD export only)
    if n.t_jacket < 0:
        raise ValueError(f"t_jacket_mm must be >= 0, got {_j.get('t_jacket_mm')}")
    n.wall_material = _j.get("wall_material", "constant")
    n.k_wall        = _j["k_wall_W_mK"]               # W/m-K (used when wall_material == 'constant')
    n.k_w           = materials.get(n.wall_material, n.k_wall)
    n.T_wg_allow    = _j["T_wg_allow_K"]              # K
    n.T_wl_allow   = _j.get("T_wl_allow_K")          # K  coolant-side wall limit (report check only); None = no check

    # --- channel count rule (step 2): most channels that fit at the throat ---
    n.land_min     = _j["land_min_mm"] * 1e-3        # m

    # --- roughness for the friction factor (Eq. 6.36) ---
    n.eps_rough    = _j["eps_rough_mm"] * 1e-3       # m

    # --- models: coolant properties and coolant-side correlation ---
    n.coolant_name = _j["coolant"]
    n.htc_name     = _j["coolant_htc"]
    n.fins             = bool(_j["fin_conduction"])           # lands as fins, heat_transfer/fins.py
    n.conduction_2d    = bool(_j.get("conduction_2d", False)) # 2D cross-section solid conduction (opt-in)
    n.entrance         = bool(_j["entrance_effects"])         # developing flow near the coolant inlet
    n.hg_margin        = float(_j.get("hg_margin", 1.0))      # explicit multiplier on Bartz h_g
    n.rough_gnielinski = bool(_j.get("rough_gnielinski", False))  # rough Darcy xi in Gnielinski (opt-in)

    n.JACKET = Jacket(t_w=n.t_w, k_w=n.k_w, p_l_in=n.p_l_in, T_l_in=n.T_l_in,
                      eps_rough=n.eps_rough, counterflow=n.counterflow,
                      fluid=coolant.get(n.coolant_name), hl=coolant_side.get(n.htc_name),
                      hl_name=n.htc_name, fins=n.fins, entrance=n.entrance,
                      hg_margin=n.hg_margin, rough_gnielinski=n.rough_gnielinski,
                      wall_material=n.wall_material, t_jacket=n.t_jacket,
                      conduction_2d=n.conduction_2d)
    return n


# regen.yaml's jacket as module attributes (ji.JACKET, ji.t_w, ...)
globals().update(vars(from_config(c.CFG)))
