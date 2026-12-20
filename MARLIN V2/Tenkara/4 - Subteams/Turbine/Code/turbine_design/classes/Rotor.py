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
    design_state: Optional[Rotor_Thermodynamic_State] = None

    # geometry
    c: Optional[float] = None # chord
    bx: Optional[float] = None # axial chord
    h: Optional[float] = None # height
    beta2_metal: Optional[float] = None # metal angle at inlet
    beta3_metal: Optional[float] = None # metal angle at exit

    r2: Optional[float] = None # inlet radius
    r3: Optional[float] = None # exit radius (= inlet radius for our case)
    rhub3: Optional[float] = None # hub radius
    rhub2: Optional[float] = None # hub radius
    rmean2: Optional[float] = None # mean radius at inlet
    rmean3: Optional[float] = None # mean radius at exit

    area2: Optional[float] = None # inlet area
    area3: Optional[float] = None # exit area

    num_blades: Optional[int] = None # number of blades
    pitch: Optional[float] = None # pitch
    blade_spacing: Optional[float] = None # blade spacing

    blade_geometries: Optional[list[BladeGeometry]] = None
    meanline_blade_geometry: Optional[BladeGeometry] = None

    model: Optional[cq.Workplane] = None # cadquery model

    # design parameters
    design_rom: Optional[float] = None # design rotational speed
    design_torque: Optional[float] = None # design torque
    design_power: Optional[float] = None # design power
    design_pressure: Optional[float] = None # design pressure
    design_temperature: Optional[float] = None # design temperature
    design_mass_flow: Optional[float] = None # design mass flow
    design_efficiency: Optional[float] = None # design efficiency

    # additional parameters
    sub_params: Optional[dict] = field(default_factory=dict) # sub-parameters to add things as necessary

    def __str__(self):
        val = f"Rotor:\n"
        val += f"  chord: {self.c}\n"
        val += f"  axial chord: {self.bx}\n"
        val += f"  height: {self.h}\n"
        val += f"  metal angle at inlet: {self.beta_metal_2}\n"
        val += f"  metal angle at exit: {self.beta_metal_3}\n"
        val += f"  inlet radius: {self.r_2}\n"
        val += f"  exit radius: {self.r_3}\n"
        val += f"  hub radius at exit: {self.r_hub_3}\n"
        val += f"  hub radius at inlet: {self.r_hub_2}\n"
        val += f"  mean radius at inlet: {self.r_mean_2}\n"
        val += f"  mean radius at exit: {self.r_mean_3}\n"
        val += f"  inlet area: {self.area_2}\n"
        val += f"  exit area: {self.area_3}\n"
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

    # gas properties for eval state
    gamma2: Optional[float] = None # specific heat ratio
    R2: Optional[float] = None # specific gas constant
    cp2: Optional[float] = None # specific heat at constant pressure

    gamma3: Optional[float] = None # specific heat ratio
    R3: Optional[float] = None # specific gas constant
    cp3: Optional[float] = None # specific heat at constant pressure

    # thermodynamic properties at the rotor
    P2: Optional[float] = None # pressure at inlet
    P02: Optional[float] = None # stagnation pressure at inlet
    T2: Optional[float] = None # temperature at inlet
    T02: Optional[float] = None # stagnation temperature at inlet
    v2: Optional[float] = None # velocity at inlet
    T02_rel_is: Optional[float] = None # relative stagnation temperature at inlet (isentropic)
    P02_rel_is: Optional[float] = None # relative stagnation pressure at inlet
    T02_rel: Optional[float] = None # relative stagnation temperature at inlet
    P02_rel: Optional[float] = None # relative stagnation pressure at inlet

    P02_rel: Optional[float] = None # relative stagnation pressure at inlet
    T02_rel: Optional[float] = None # relative stagnation temperature at inlet

    w2: Optional[float] = None # relative velocity at inlet
    u2: Optional[float] = None # blade velocity at inlet
    M2: Optional[float] = None # Mach number at inlet
    M2_rel: Optional[float] = None # relative Mach number at inlet
    alpha2: Optional[float] = None # flow angle at inlet
    beta2: Optional[float] = None # blade angle at inlet

    T03_rel: Optional[float] = None # relative stagnation temperature at exit
    T03_rel_is: Optional[float] = None # relative stagnation temperature at exit (isentropic)
    T3: Optional[float] = None # temperature at exit
    T3_is: Optional[float] = None # temperature at exit (isentropic)
    T03: Optional[float] = None # stagnation temperature at exit
    P03: Optional[float] = None # stagnation pressure at exit
    P03_rel: Optional[float] = None # relative stagnation pressure at exit
    P03_rel_is: Optional[float] = None # relative stagnation pressure at exit (isentropic)
    P3: Optional[float] = None # pressure at exit
    P3_is: Optional[float] = None # pressure at exit (isentropic)

    v3: Optional[float] = None # velocity at exit
    u3: Optional[float] = None # blade velocity at exit
    w3: Optional[float] = None # relative velocity at exit
    w3_is: Optional[float] = None # relative velocity at exit (isentropic)
    alpha3: Optional[float] = None # flow angle at exit
    beta3: Optional[float] = None # blade angle at exit
    M3: Optional[float] = None # Mach number at exit
    M3_rel: Optional[float] = None # relative Mach number at exit

    mdot2: Optional[float] = None # mass flow at inlet
    mdot3: Optional[float] = None # mass flow at exit, should be equal to mdot_2 if set correctly
    mdot_diff: Optional[float] = None # difference between mdot_2 and mdot_3
    mdot_cooling: Optional[float] = None # mass flow of cooling air
    mdot_cooling_fraction: Optional[float] = None # fraction of cooling air mass flow to total mass flow

    efficiency: Optional[float] = None # efficiency of the turbine
    y_loss: Optional[float] = None # loss coefficient of the rotor
    power_ideal: Optional[float] = None # ideal power of the turbine
    power_actual: Optional[float] = None # actual power of the turbine
    rpm: Optional[float] = None # revolutions per minute of the turbine

    def __str__(self):
        # returns all the attributes of the rotor thermodynamic state in a readable format
        val = f"Rotor Thermodynamic State:\n"
        val += f"  gamma_2: {self.gamma_2}\n"
        val += f"  R_2: {self.R_2}\n"
        val += f"  c_p_2: {self.c_p_2}\n"
        val += f"  gamma_3: {self.gamma_3}\n"
        val += f"  R_3: {self.R_3}\n"
        val += f"  c_p_3: {self.c_p_3}\n"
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
        val += f"  mdot_2: {self.mdot_2}\n"
        val += f"  mdot_3: {self.mdot_3}\n"
        val += f"  mdot_diff: {self.mdot_diff}\n"
        val += f"  efficiency: {self.efficiency}\n"
        val += f"  y_loss: {self.y_loss}\n"
        val += f"  power_ideal: {self.power_ideal}\n"
        val += f"  power_actual: {self.power_actual}\n"
        val += f"  rpm: {self.rpm}\n"
        return val