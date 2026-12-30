"""
Stage dataclass and Stage Result State
Author: Amanjyoti Mridha
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Literal, Optional, Tuple, Callable
from enum import Enum

import numpy as np
import json
import cadquery as cq

from .Stator import Stator, Stator_Thermodynamic_State
from .Rotor import Rotor, Rotor_Thermodynamic_State
from ..gas import gas_dynamics as gd

@dataclass
class Stage:
    stator: Stator
    rotor: Rotor

@dataclass
class OperatingPoint:
    T01: float
    P01: float
    P2: float # pressure at rotor inlet (stator exit)
    P3: float # pressure at rotor exit
    rpm: float
    alpha2: float # flow angle stator exit (degrees)
    beta3: float # rel flow angle rotor exit (degrees)
    mdot: float
    gas: gd.Gas = gd.Air()



@dataclass
class StageResult:
    stator_state: Stator_Thermodynamic_State
    rotor_state: Rotor_Thermodynamic_State
    # losses
    zeta_N: float
    zeta_R: float
    Yp_N: float # stagnation pressure loss, stator (dyn. head based)
    Yp_R: float # stagnation pressure loss, rotor (relative)
    # efficiencies
    eta_tt: float # zeta-based formula (horlock form)
    eta_tt_direct: float # (T01-T03)/(T01-T03ss) cross-check
    eta_ts: float # (h01-h03)/(h01-h3ss)
    # work
    work: float # h01-h03 [J/kg]
    work_euler: float # U2*Vt2 - U3*Vt3 [J/kg] (should equal work)
    power: float # [W]
    torque: float # [N m]
    # stage-level extras
    T03: float
    P03: float
    P3ss: float
    T3ss: float
    mdot: float
    mdot_diff: float # mdot_2 - mdot_3 (objective function)
    converged: bool = True
    extras: dict = field(default_factory=dict)

class RadialEquilibriumType(Enum):
    NONE = 0
    FREE_VORTEX = 1
    FORCED_VORTEX = 2
    EXPONENTIAL = 3
    FIXED_ALPHA = 4

@dataclass
class RadialEquilibriumParams:
    v2_t_function: Optional[Callable] = None
    v3_t_function: Optional[Callable] = None
    re_type: RadialEquilibriumType = RadialEquilibriumType.NONE

