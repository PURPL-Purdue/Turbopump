"""
Nozzle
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

@dataclass
class Nozzle:
    # nozzle class
    # nozzle properties
    design_P01: Optional[float] = None # nominal stagnation pressure at inlet
    design_T01: Optional[float] = None # nominal stagnation temperature at inlet
    design_rho01: Optional[float] = None # nominal stagnation density at inlet
    design_P02: Optional[float] = None # nominal stagnation pressure at exit
    design_T02: Optional[float] = None # nominal stagnation temperature at exit
    design_rho02: Optional[float] = None # nominal stagnation density at exit
    design_P1: Optional[float] = None # pressure at inlet
    design_P2: Optional[float] = None # pressure at exit
    design_T1: Optional[float] = None # temperature at inlet
    design_T2: Optional[float] = None # temperature at exit

    design_v1: Optional[float] = None # velocity at inlet
    design_v2: Optional[float] = None # velocity at exit
    design_M1: Optional[float] = None # Mach number at inlet
    design_M2: Optional[float] = None # Mach number at exit

    design_mdot: Optional[float] = None # mass flow rate 

    # design gas properties
    design_gamma: Optional[float] = None # specific heat ratio
    design_R: Optional[float] = None # specific gas constant
    design_c_p: Optional[float] = None # specific heat at constant pressure

    # Geometric properties of the nozzle
    A_inlet: Optional[float] = None # inlet area
    A_exit: Optional[float] = None # exit area
    A_throat: Optional[float] = None # throat area
    epsilon: Optional[float] = None # expansion ratio

    def __str__(self):
        val = f"Nozzle:\n"
        val += f"  design_P01: {self.design_P01}\n"
        val += f"  design_T01: {self.design_T01}\n"
        val += f"  design_rho01: {self.design_rho01}\n"
        val += f"  design_P02: {self.design_P02}\n"
        val += f"  design_T02: {self.design_T02}\n"
        val += f"  design_rho02: {self.design_rho02}\n"
        val += f"  design_P1: {self.design_P1}\n"
        val += f"  design_P2: {self.design_P2}\n"
        val += f"  design_T1: {self.design_T1}\n"
        val += f"  design_T2: {self.design_T2}\n"
        val += f"  design_v1: {self.design_v1}\n"
        val += f"  design_v2: {self.design_v2}\n"
        val += f"  design_M1: {self.design_M1}\n"
        val += f"  design_M2: {self.design_M2}\n"
        val += f"  design_mdot: {self.design_mdot}\n"
        val += f"  design_gamma: {self.design_gamma}\n"
        val += f"  design_R: {self.design_R}\n"
        val += f"  design_c_p: {self.design_c_p}\n"
        val += f"  A_inlet: {self.A_inlet}\n"
        val += f"  A_exit: {self.A_exit}\n"
        val += f"  A_throat: {self.A_throat}\n"
        val += f"  epsilon: {self.epsilon}\n"
        return val
