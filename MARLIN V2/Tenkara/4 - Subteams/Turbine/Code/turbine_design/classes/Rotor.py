"""
Rotor dataclass and thermodynamic state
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
class Rotor:
    # if none = not initialized/calculated yet

    # velocity triangle components (nominal)
    # from ME533 convention use 2-3 (inlet to exit)

    # geometry
    c: float # chord
    bx: float # axial chord
    h: float # height
    beta2_metal: float # metal angle at inlet
    beta3_metal: float # metal angle at exit

    r2: float # inlet radius
    r3: float # exit radius (= inlet radius for our case)
    rhub3: float # hub radius
    rhub2: float # hub radius
    rmean2: float # mean radius at inlet
    rmean3: float # mean radius at exit

    area2: float # inlet area
    area3: float # exit area

    num_blades: int # number of blades
    pitch: float # pitch
    blade_spacing: float # blade spacing

    blade_geometries: Optional[list[BladeGeometry]] = None
    meanline_blade_geometry: Optional[BladeGeometry] = None

    model: Optional[cq.Workplane] = None # cadquery model

    # design parameters
    design_state: Optional[Rotor_Thermodynamic_State] = None

    # additional parameters
    sub_params: Optional[dict] = field(default_factory=dict) # sub-parameters to add things as necessary

    def __str__(self):
        val = f"Rotor:\n"
        val += f"  chord: {self.c}\n"
        val += f"  axial chord: {self.bx}\n"
        val += f"  height: {self.h}\n"
        val += f"  metal angle at inlet: {self.beta2_metal}\n"
        val += f"  metal angle at exit: {self.beta3_metal}\n"
        val += f"  inlet radius: {self.r2}\n"
        val += f"  exit radius: {self.r3}\n"
        val += f"  hub radius at exit: {self.rhub3}\n"
        val += f"  hub radius at inlet: {self.rhub2}\n"
        val += f"  mean radius at inlet: {self.rmean2}\n"
        val += f"  mean radius at exit: {self.rmean3}\n"
        val += f"  inlet area: {self.area2}\n"
        val += f"  exit area: {self.area3}\n"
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
class Rotor_Thermodynamic_State:
    # thermodynamic state at the rotor for a given condition
    # none = not initialized/calculated yet
    # convention: in rotation dir pos, away is neg

    # gas properties for eval state
    gamma2: float # specific heat ratio
    R2: float # specific gas constant
    cp2: float # specific heat at constant pressure

    gamma3: float # specific heat ratio
    R3: float # specific gas constant
    cp3: float # specific heat at constant pressure

    # thermodynamic properties at the rotor
    P2: float # pressure at inlet
    P02: float # stagnation pressure at inlet
    T2: float # temperature at inlet
    T02: float # stagnation temperature at inlet
    v2: float # velocity at inlet
    T02_rel_is: float # relative stagnation temperature at inlet (isentropic)
    P02_rel_is: float # relative stagnation pressure at inlet
    T02_rel: float # relative stagnation temperature at inlet
    P02_rel: float # relative stagnation pressure at inlet

    P02_rel: float # relative stagnation pressure at inlet
    T02_rel: float # relative stagnation temperature at inlet

    w2: float # relative velocity at inlet
    u2: float # blade velocity at inlet
    M2: float # Mach number at inlet
    M2_rel: float # relative Mach number at inlet
    alpha2: float # flow angle at inlet
    beta2: float # blade angle at inlet

    T03_rel: float # relative stagnation temperature at exit
    T03_rel_is: float # relative stagnation temperature at exit (isentropic)
    T3: float # temperature at exit
    T3_is: float # temperature at exit (isentropic)
    T03: float # stagnation temperature at exit
    P03: float # stagnation pressure at exit
    P03_rel: float # relative stagnation pressure at exit
    P03_rel_is: float # relative stagnation pressure at exit (isentropic)
    P3: float # pressure at exit
    P3_is: float # pressure at exit (isentropic)

    v3: float # velocity at exit
    u3: float # blade velocity at exit
    w3: float # relative velocity at exit
    w3_is: float # relative velocity at exit (isentropic)
    alpha3: float # flow angle at exit
    beta3: float # blade angle at exit
    M3: float # Mach number at exit
    M3_rel: float # relative Mach number at exit

    mdot2: float # mass flow at inlet
    mdot3: float # mass flow at exit, should be equal to mdot_2 if set correctly
    mdot_diff: float # difference between mdot_2 and mdot_3
    mdot_cooling: float # mass flow of cooling air
    mdot_cooling_fraction: float # fraction of cooling air mass flow to total mass flow

    efficiency: float # efficiency of the turbine
    y_loss: float # loss coefficient of the rotor
    power_ideal: float # ideal power of the turbine
    power_actual: float # actual power of the turbine
    rpm: float # revolutions per minute of the turbine

    def vt2(self):
        "tangential inlet flow velocity component"
        return self.v2 * np.sin(np.radians(self.alpha2))

    def vx2(self):
        "axial inlet flow velocity component"
        return self.v2 * np.cos(np.radians(self.alpah2))

    def vt3(self):
        "tangential outlet flow velocity component"
        return self.v3 * np.sin(np.radians(self.alpha3))

    def vx3(self):
        "axial outlet flow velocity component"
        return self.v3 * np.cos(np.radians(self.alpha3))

    def wt2(self):
        "tangential inlet relative flow velocity component"
        return self.w2 * np.sin(np.radians(self.beta2))

    def wx2(self):
        "axial inlet relative flow velocity component"
        return self.w2 * np.cos(np.radians(self.beta2))

    def wt3(self):
        "tangential outlet relative flow velocity component"
        return self.w3 * np.sin(np.radians(self.beta3))

    def wx3(self):
        "axial outlet relative flow velocity component"
        return self.w3 * np.cos(np.radians(self.beta3))

    def __str__(self):
        # returns all the attributes of the rotor thermodynamic state in a readable format
        val = f"Rotor Thermodynamic State:\n"
        val += f"  gamma_2: {self.gamma2}\n"
        val += f"  R_2: {self.R2}\n"
        val += f"  c_p_2: {self.cp2}\n"
        val += f"  gamma_3: {self.gamma3}\n"
        val += f"  R_3: {self.R3}\n"
        val += f"  c_p_3: {self.cp3}\n"
        val += f"  P2: {self.P2}\n"
        val += f"  P02: {self.P02}\n"
        val += f"  T2: {self.T2}\n"
        val += f"  T02: {self.T02}\n"
        val += f"  v2: {self.v2}\n"
        val += f"  T02_rel_is: {self.T02_rel_is}\n"
        val += f"  P02_rel_is: {self.P02_rel_is}\n"
        val += f"  T02_rel: {self.T02_rel}\n"
        val += f"  P02_rel: {self.P02_rel}\n"
        val += f"  w2: {self.w2}\n"
        val += f"  u2: {self.u2}\n"
        val += f"  M2: {self.M2}\n"
        val += f"  M2_rel: {self.M2_rel}\n"
        val += f"  alpha2: {self.alpha2}\n"
        val += f"  beta2: {self.beta2}\n"
        val += f"  T03_rel: {self.T03_rel}\n"
        val += f"  T03_rel_is: {self.T03_rel_is}\n"
        val += f"  T3: {self.T3}\n"
        val += f"  T3_is: {self.T3_is}\n"
        val += f"  T03: {self.T03}\n"
        val += f"  P03: {self.P03}\n"
        val += f"  P03_rel: {self.P03_rel}\n"
        val += f"  P03_rel_is: {self.P03_rel_is}\n"
        val += f"  P3: {self.P3}\n"
        val += f"  P3_is: {self.P3_is}\n"
        val += f"  v3: {self.v3}\n"
        val += f"  u3: {self.u3}\n"
        val += f"  w3: {self.w3}\n"
        val += f"  w3_is: {self.w3_is}\n"
        val += f"  alpha3: {self.alpha3}\n"
        val += f"  beta3: {self.beta3}\n"
        val += f"  M3: {self.M3}\n"
        val += f"  M3_rel: {self.M3_rel}\n"
        val += f"  mdot_2: {self.mdot2}\n"
        val += f"  mdot_3: {self.mdot3}\n"
        val += f"  mdot_diff: {self.mdot_diff}\n"
        val += f"  efficiency: {self.efficiency}\n"
        val += f"  y_loss: {self.y_loss}\n"
        val += f"  power_ideal: {self.power_ideal}\n"
        val += f"  power_actual: {self.power_actual}\n"
        val += f"  rpm: {self.rpm}\n"
        return val