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

    # Design values for the stator
    design_state: Optional[Stator_Thermodynamic_State] = None

    # Geometric properties of the stator
    c: Optional[float] = None # chord
    bx: Optional[float] = None # axial chord
    h: Optional[float] = None # height
    alpha1_metal: Optional[float] = None # metal angle at inlet
    alpha2_metal: Optional[float] = None # metal angle at exit

    r1: Optional[float] = None # inlet radius
    r2: Optional[float] = None # exit radius (= inlet radius for our case)
    rmean1: Optional[float] = None # mean radius at inlet
    rmean2: Optional[float] = None # mean radius at exit
    rhub1: Optional[float] = None # hub radius
    rhub2: Optional[float] = None # hub radius

    area1: Optional[float] = None # inlet area
    area2: Optional[float] = None # exit area

    num_blades: Optional[int] = None # number of blades
    pitch: Optional[float] = None # pitch
    blade_spacing: Optional[float] = None # blade spacing

    blade_geometries: Optional[list[BladeGeometry]] = None
    meanline_blade_geometry: Optional[BladeGeometry] = None

    model: Optional[cq.Workplane] = None # cadquery model

    # additional stator properties
    sub_params: Optional[dict] = field(default_factory=dict)

    def __str__(self):
        val = f"Stator:\n"
        val += f"  chord: {self.c}\n"
        val += f"  height: {self.h}\n"
        val += f"  metal angle at inlet: {self.alpha_metal_1}\n"
        val += f"  metal angle at exit: {self.alpha_metal_2}\n"
        val += f"  inlet radius: {self.r_1}\n"
        val += f"  exit radius: {self.r_2}\n"
        val += f"  mean radius at inlet: {self.r_mean_1}\n"
        val += f"  mean radius at exit: {self.r_mean_2}\n"
        val += f"  hub radius at inlet: {self.r_hub_1}\n"
        val += f"  hub radius at exit: {self.r_hub_2}\n"
        val += f"  inlet area: {self.area_1}\n"
        val += f"  exit area: {self.area_2}\n"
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

    # gas properties for eval state
    gamma1: Optional[float] = None # specific heat ratio
    R1: Optional[float] = None # specific gas constant
    cp1: Optional[float] = None # specific heat at constant pressure

    gamma2: Optional[float] = None # specific heat ratio
    R2: Optional[float] = None # specific gas constant
    cp2: Optional[float] = None # specific heat at constant pressure

    # thermodynamic properties at the stator
    V1: Optional[float] = None # velocity at inlet
    V2: Optional[float] = None # velocity at exit
    V2_is: Optional[float] = None # velocity at exit (isentropic)

    alpha1: Optional[float] = None # flow angle at inlet
    alpha2: Optional[float] = None # flow angle at exit

    M1: Optional[float] = None # Mach number at inlet
    M2: Optional[float] = None # Mach number at exit

    P1: Optional[float] = None # pressure at inlet
    P01: Optional[float] = None # stagnation pressure at inlet
    T1: Optional[float] = None # temperature at inlet
    T01: Optional[float] = None # stagnation temperature at inlet

    P2: Optional[float] = None # pressure at exit
    P2_is: Optional[float] = None # pressure at exit (isentropic)
    P02: Optional[float] = None # stagnation pressure at exit
    P02_is: Optional[float] = None # stagnation pressure at exit (isentropic)
    T2: Optional[float] = None # temperature at exit
    T2_is: Optional[float] = None # temperature at exit (isentropic)
    T02: Optional[float] = None # stagnation temperature at exit
    T02_is: Optional[float] = None # stagnation temperature at exit (isentropic)

    mdot1: Optional[float] = None # mass flow at inlet
    mdot2: Optional[float] = None # mass flow at exit, should be equal to mdot_1 if set correctly
    mdot_diff: Optional[float] = None # difference between mdot_1 and mdot_2

    efficiency: Optional[float] = None # efficiency of the stator
    y_loss: Optional[float] = None # loss coefficient of the stator

    def __str__(self):
        val = f"Stator Thermodynamic State:\n"
        val += f"  gamma_1: {self.gamma_1}\n"
        val += f"  R_1: {self.R_1}\n"
        val += f"  c_p_1: {self.c_p_1}\n"
        val += f"  gamma_2: {self.gamma_2}\n"
        val += f"  R_2: {self.R_2}\n"
        val += f"  c_p_2: {self.c_p_2}\n"
        val += f"  V1: {self.V1}\n"
        val += f"  V2: {self.V2}\n"
        val += f"  V2_is: {self.V2_is}\n"
        val += f"  alpha_1: {self.alpha_1}\n"
        val += f"  alpha_2: {self.alpha_2}\n"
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
        val += f"  mdot_1: {self.mdot_1}\n"
        val += f"  mdot_2: {self.mdot_2}\n"
        val += f"  mdot_diff: {self.mdot_diff}\n"
        val += f"  efficiency: {self.efficiency}\n"
        val += f"  y_loss: {self.y_loss}\n"
        return val