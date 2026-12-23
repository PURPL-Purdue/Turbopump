"""
Engine definition, read from regen.yaml (engine, chamber, contour sections).

Every script imports this so they all describe the same engine. Values are
set in regen.yaml, not here; this file only names them and converts to SI.

from_config(cfg) builds the same names from any config dict (the design app
uses it for unsaved edits and saved cases). Importing this module builds them
from regen.yaml, so `from engine import engine_inputs as ei; ei.OF` works as before.
"""
import math
from types import SimpleNamespace

import numpy as np
from util import config as c

# ============================== UNIT CONVERSIONS ===========================
PSI_TO_PA = 6894.76
PSI_TO_BAR = 0.0689476
N_TO_LBF = 0.224809
M_TO_IN = 39.37
G0 = 9.80665


def from_config(cfg):
    """Engine definition from a full config dict (same layout as regen.yaml)."""
    _e, _ch, _co = cfg["engine"], cfg["chamber"], cfg["contour"]
    n = SimpleNamespace(PSI_TO_PA=PSI_TO_PA, PSI_TO_BAR=PSI_TO_BAR, N_TO_LBF=N_TO_LBF,
                        M_TO_IN=M_TO_IN, G0=G0)

    # ============================== PROPELLANTS ============================
    n.reac_names = list(_e["reactants"])
    n.T_reactant = np.array(_e["T_reactant_K"], dtype=float)
    n.fuel_weights = np.array(_e["fuel_weights"], dtype=float)
    n.oxidant_weights = np.array(_e["oxidant_weights"], dtype=float)
    n.fuel_dH_vap = _e["fuel_dH_vap_kJ_per_mol"] * 1e3 / (_e["fuel_molar_mass_g_per_mol"] * 1e-3)  # J/kg

    # ============================== OPERATING POINT ========================
    n.F_target_lbf = _e["F_target_lbf"]
    n.p0_psi = _e["p0_psi"]
    n.pa_psi = _e["pa_psi"]
    n.OF = _e["OF"]
    n.m_dot_pump_max = _e["m_dot_pump_max_kg_s"]
    n.c_star_eff = _e["c_star_eff"]
    n.c_thrust_eff = _e["c_thrust_eff"]

    # ============================== CHAMBER ================================
    n.contraction_ratio = _ch["contraction_ratio"]
    n.lstar = _ch["lstar_m"]

    # ============================== CONTOUR ================================
    n.theta_conv_deg = _co["theta_conv_deg"]
    n.R_conv_over_Rt = float(_co.get("R_conv_over_Rt", 0.0))
    n.R_up_over_Rt = _co["R_up_over_Rt"]
    n.R_down_over_Rt = _co["R_down_over_Rt"]
    n.bell_percent = int(_co["bell_percent"])

    # ============================== SI VERSIONS ============================
    n.p0_Pa = n.p0_psi * PSI_TO_PA
    n.p0_bar = n.p0_psi * PSI_TO_BAR
    n.pa_Pa = n.pa_psi * PSI_TO_PA
    n.pa_bar = n.pa_psi * PSI_TO_BAR
    n.theta_conv = math.radians(n.theta_conv_deg)
    return n


# regen.yaml's engine as module attributes (ei.OF, ei.p0_Pa, ...)
globals().update({k: v for k, v in vars(from_config(c.CFG)).items()})
