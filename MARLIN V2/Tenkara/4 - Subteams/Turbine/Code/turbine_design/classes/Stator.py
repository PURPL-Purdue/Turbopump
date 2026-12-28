"""
Stator dataclass and thermodynamic state
Author: Amanjyoti Mridha
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Literal, Optional, Tuple
from enum import Enum

import numpy as np
import json
import cadquery as cq

from .BladeGeometry import BladeGeometry

@dataclass
class Stator:
    # stator class
    # states 1-2

    # Geometric properties of the stator
    c: float # chord
    bx: float # axial chord
    h: float # height
    alpha1_metal: float # metal angle at inlet
    alpha2_metal: float # metal angle at exit

    r1: float # inlet radius
    r2: float # exit radius (= inlet radius for our case)
    rmean1: float # mean radius at inlet
    rmean2: float # mean radius at exit
    rhub1: float # hub radius
    rhub2: float # hub radius

    area1: float # inlet area
    area2: float # exit area

    num_blades: int # number of blades
    pitch: float # pitch
    blade_spacing: float # blade spacing

    blade_geometries: list[BladeGeometry] = field(default_factory=list)
    meanline_blade_geometry: Optional[BladeGeometry] = None

    model: Optional[cq.Workplane] = None # cadquery model

    # additional stator properties
    sub_params: Optional[dict] = field(default_factory=dict)

    # Design values for the stator
    design_state: Optional[Stator_Thermodynamic_State] = None

    def __str__(self):
        val = f"Stator:\n"
        val += f"  chord: {self.c}\n"
        val += f"  height: {self.h}\n"
        val += f"  metal angle at inlet: {self.alpha1_metal}\n"
        val += f"  metal angle at exit: {self.alpha2_metal}\n"
        val += f"  inlet radius: {self.r1}\n"
        val += f"  exit radius: {self.r2}\n"
        val += f"  mean radius at inlet: {self.rmean1}\n"
        val += f"  mean radius at exit: {self.rmean2}\n"
        val += f"  hub radius at inlet: {self.rhub1}\n"
        val += f"  hub radius at exit: {self.rhub2}\n"
        val += f"  inlet area: {self.area1}\n"
        val += f"  exit area: {self.area2}\n"
        val += f"  number of blades: {self.num_blades}\n"
        val += f"  pitch: {self.pitch}\n"
        val += f"  blade spacing: {self.blade_spacing}\n"
        if self.blade_geometries is not None:
            for i, bg in enumerate(self.blade_geometries):
                val += f"    Blade Geometry {i}:\n{bg}\n"
        else:
            val += "    No blade geometries defined.\n"
        if self.design_state is not None:
            val += f"  Design State:\n"
            design_state_str = str(self.design_state).replace("\n", "\n    ")
            val += f"    {design_state_str}\n"
        return val

@dataclass
class Stator_Thermodynamic_State:
    # thermodynamic state at the stator for a given condition
    # none = not initialized/calculated yet
    # convention: in rotation dir pos, away is neg

    # gas properties for eval state
    gamma1: float # specific heat ratio
    R1: float # specific gas constant
    cp1: float # specific heat at constant pressure

    gamma2: float # specific heat ratio
    R2: float # specific gas constant
    cp2: float # specific heat at constant pressure

    # thermodynamic properties at the stator
    v1: float # velocity at inlet
    v2: float # velocity at exit
    v2_is: float # velocity at exit (isentropic)

    alpha1: float # flow angle at inlet deg
    alpha2: float # flow angle at exit deg

    M1: float # Mach number at inlet
    M2: float # Mach number at exit

    P1: float # pressure at inlet
    P01: float # stagnation pressure at inlet
    T1: float # temperature at inlet
    T01: float # stagnation temperature at inlet

    P2: float # pressure at exit
    P2_is: float # pressure at exit (isentropic)
    P02: float # stagnation pressure at exit
    P02_is: float # stagnation pressure at exit (isentropic)
    T2: float # temperature at exit
    T2_is: float # temperature at exit (isentropic)
    T02: float # stagnation temperature at exit
    T02_is: float # stagnation temperature at exit (isentropic)

    mdot1: float # mass flow at inlet
    mdot2: float # mass flow at exit, should be equal to mdot_1 if set correctly
    mdot_diff: float # difference between mdot_1 and mdot_2

    efficiency: float # efficiency of the stator
    y_loss: float # loss coefficient of the stator

    def vt1(self):
        "tangential inlet flow velocity component"
        return self.v1 * np.sin(np.radians(self.alpha1))

    def vx1(self):
        "axial inlet flow velocity component"
        return self.v1 * np.cos(np.radians(self.alpah1))

    def vt2(self):
        "tangential outlet flow velocity component"
        return self.v2 * np.sin(np.radians(self.alpha2))

    def vx2(self):
        "axial outlet flow velocity component"
        return self.v2 * np.cos(np.radians(self.alpha2))

    def __str__(self):
        val = f"Stator Thermodynamic State:\n"
        val += f"  gamma_1: {self.gamma1}\n"
        val += f"  R_1: {self.R1}\n"
        val += f"  c_p_1: {self.cp1}\n"
        val += f"  gamma_2: {self.gamma2}\n"
        val += f"  R_2: {self.R2}\n"
        val += f"  c_p_2: {self.cp2}\n"
        val += f"  v1: {self.v1}\n"
        val += f"  v2: {self.v2}\n"
        val += f"  v2_is: {self.v2_is}\n"
        val += f"  alpha_1: {self.alpha1}\n"
        val += f"  alpha_2: {self.alpha2}\n"
        val += f"  M1: {self.M1}\n"
        val += f"  M2: {self.M2}\n"
        val += f"  P1: {self.P1}\n"
        val += f"  P01: {self.P01}\n"
        val += f"  T1: {self.T1}\n"
        val += f"  T01: {self.T01}\n"
        val += f"  P2: {self.P2}\n"
        val += f"  P2_is: {self.P2_is}\n"
        val += f"  P02: {self.P02}\n"
        val += f"  P02_is: {self.P02_is}\n"
        val += f"  T2: {self.T2}\n"
        val += f"  T2_is: {self.T2_is}\n"
        val += f"  T02: {self.T02}\n"
        val += f"  T02_is: {self.T02_is}\n"
        val += f"  mdot_1: {self.mdot1}\n"
        val += f"  mdot_2: {self.mdot2}\n"
        val += f"  mdot_diff: {self.mdot_diff}\n"
        val += f"  efficiency: {self.efficiency}\n"
        val += f"  y_loss: {self.y_loss}\n"
        return val