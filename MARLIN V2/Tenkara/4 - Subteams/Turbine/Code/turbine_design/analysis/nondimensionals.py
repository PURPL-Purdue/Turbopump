
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Literal, Optional
import numpy as np

from classes import Stage, StageResult, OperatingPoint
from ..gas import gas_dynamics as gd

"""
Non-dimensional parameters
"""
def nondimensional_params(stage: Stage, res: StageResult, 
                          op: OperatingPoint,
                          T_ref: float = 288.15, P_ref: float = 101325.0) -> dict:
    """Non-dimensional groups for the stage.

    D: reference diameter [m]; default = rotor mean diameter
    mu: dynamic viscosity at inlet [Pa s]
    N: rotational speed in rad/s
    """
    T01, P01 = res.stator_state.T01, res.stator_state.P01
    st, ro = stage.stator, stage.rotor
    ss, rs = res.stator_state, res.rotor_state
    gas = op.gas
    g = rs.gamma3
    R = gas.get_specific_gas_constant()
    omega = op.rpm * 2.0 * math.pi / 60.0
    D = 2.0 * (ro.rmean2 if ro.rmean2 is not None else st.rmean2)
    mu = gas.get_dynamic_viscosity(T01, P01)
    nu = mu / (P01 / (R * T01)) # kinematic viscosity at 01
    theta, delta = T01 / T_ref, P01 / P_ref
    U_mean = 0.5 * (res.rotor_state.u2 + res.rotor_state.u3)

    out = {
        "flow_param": res.mdot * math.sqrt(R * T01) / (P01 * D**2),
        "PR_tt": P01 / res.P03,
        "PR_ts": P01 / rs.P3,
        "mech_mach": omega * D / math.sqrt(g * R * T01),
        "Re": omega * D**2 / nu,
        "mdot_corrected": res.mdot * math.sqrt(theta) / delta,
        "N_corrected_rpm": op.rpm / math.sqrt(theta),
        "stage_loading": res.work / U_mean**2, # DeltaH0 / U^2
        "flow_factor_2": res.rotor_state.v2*np.cos(np.radians(res.rotor_state.alpha2)) / res.rotor_state.u2, # Vx/U at rotor inlet
        "flow_factor_3": res.rotor_state.v3*np.cos(np.radians(res.rotor_state.alpha3)) / res.rotor_state.u3, # Vx/U at rotor exit
        "D_ref": D,
    }
    for name, row in (("stator", st), ("rotor", ro)):
        out[f"h_D_{name}"] = row.h / D if row.h is not None else None
        out[f"c_D_{name}"] = row.c / D if row.c is not None else None
    return out
