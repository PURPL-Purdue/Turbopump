"""
Classes for representing the rotor and stator of a turbine and their thermodynamic states
Author: Amanjyoti Mridha
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Literal, Optional, Tuple

import numpy as np

try:
    import cadquery as cq
except ImportError as exc:  # pragma: no cover
    raise SystemExit("This script requires cadquery:  pip install cadquery") from exc


@dataclass
class BladeGeometry:
    # 2D blade geometry
    x_upper: Optional[float] = None
    x_lower: Optional[float] = None
    y_upper: Optional[float] = None
    y_lower: Optional[float] = None

    def __str__(self):
        val = f"BladeGeometry:\n"
        val += f"  len x_upper: {len(self.x_upper) if self.x_upper is not None else 0}\n"
        val += f"  len x_lower: {len(self.x_lower) if self.x_lower is not None else 0}\n"
        val += f"  len y_upper: {len(self.y_upper) if self.y_upper is not None else 0}\n"
        val += f"  len y_lower: {len(self.y_lower) if self.y_lower is not None else 0}\n"
        val += f"  max thickness: {self.get_max_thickness() if self.get_max_thickness() is not None else 'N/A'}\n"
        return val

    def get_thickness_distribution(self) -> Optional[np.ndarray]:
        if self.x_upper is None or self.x_lower is None or self.y_upper is None or self.y_lower is None:
            return None
        if len(self.x_upper) != len(self.x_lower) or len(self.y_upper) != len(self.y_lower):
            raise ValueError("Upper and lower surface arrays must have the same length.")
        thickness = np.abs(np.interp(self.x_upper, self.x_lower, self.y_lower) - self.y_upper)
        return thickness

    def get_max_thickness(self) -> Optional[float]:
        thickness_distribution = self.get_thickness_distribution()
        if thickness_distribution is None:
            return None
        return np.max(thickness_distribution)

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
    beta_metal_2: Optional[float] = None # metal angle at inlet
    beta_metal_3: Optional[float] = None # metal angle at exit

    r_2: Optional[float] = None # inlet radius
    r_3: Optional[float] = None # exit radius (= inlet radius for our case)
    r_hub_3: Optional[float] = None # hub radius
    r_hub_2: Optional[float] = None # hub radius
    r_mean_2: Optional[float] = None # mean radius at inlet
    r_mean_3: Optional[float] = None # mean radius at exit

    area_2: Optional[float] = None # inlet area
    area_3: Optional[float] = None # exit area

    num_blades: Optional[int] = None # number of blades
    pitch: Optional[float] = None # pitch
    blade_spacing: Optional[float] = None # blade spacing

    blade_geometries: Optional[list[BladeGeometry]] = None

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
    gamma_2: Optional[float] = None # specific heat ratio
    R_2: Optional[float] = None # specific gas constant
    c_p_2: Optional[float] = None # specific heat at constant pressure

    gamma_3: Optional[float] = None # specific heat ratio
    R_3: Optional[float] = None # specific gas constant
    c_p_3: Optional[float] = None # specific heat at constant pressure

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

    mdot_2: Optional[float] = None # mass flow at inlet
    mdot_3: Optional[float] = None # mass flow at exit, should be equal to mdot_2 if set correctly
    mdot_diff: Optional[float] = None # difference between mdot_2 and mdot_3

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


@dataclass
class Stator_Thermodynamic_State:
    # thermodynamic state at the stator for a given condition
    # none = not initialized/calculated yet

    # gas properties for eval state
    gamma_1: Optional[float] = None # specific heat ratio
    R_1: Optional[float] = None # specific gas constant
    c_p_1: Optional[float] = None # specific heat at constant pressure

    gamma_2: Optional[float] = None # specific heat ratio
    R_2: Optional[float] = None # specific gas constant
    c_p_2: Optional[float] = None # specific heat at constant pressure

    # thermodynamic properties at the stator
    V1: Optional[float] = None # velocity at inlet
    V2: Optional[float] = None # velocity at exit
    V2_is: Optional[float] = None # velocity at exit (isentropic)

    alpha_1: Optional[float] = None # flow angle at inlet
    alpha_2: Optional[float] = None # flow angle at exit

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

    mdot_1: Optional[float] = None # mass flow at inlet
    mdot_2: Optional[float] = None # mass flow at exit, should be equal to mdot_1 if set correctly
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

@dataclass
class Stator:
    # stator class
    # states 1-2

    # Design values for the stator
    design_state: Optional[Stator_Thermodynamic_State] = None

    # Geometric properties of the stator
    c: Optional[float] = None # chord
    h: Optional[float] = None # height
    alpha_metal_1: Optional[float] = None # metal angle at inlet
    alpha_metal_2: Optional[float] = None # metal angle at exit

    r_1: Optional[float] = None # inlet radius
    r_2: Optional[float] = None # exit radius (= inlet radius for our case)
    r_mean_1: Optional[float] = None # mean radius at inlet
    r_mean_2: Optional[float] = None # mean radius at exit
    r_hub_1: Optional[float] = None # hub radius
    r_hub_2: Optional[float] = None # hub radius

    area_1: Optional[float] = None # inlet area
    area_2: Optional[float] = None # exit area

    num_blades: Optional[int] = None # number of blades
    pitch: Optional[float] = None # pitch
    blade_spacing: Optional[float] = None # blade spacing

    blade_geometries: Optional[list[BladeGeometry]] = None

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
class Stage:
    stator: Stator
    rotor: Rotor
    # inlet stagnation state + gas
    T01: float
    P01: float
    gamma: float
    R: float
    rpm: float
    # flow angles
    alpha2_deg: float # absolute flow angle at stator exit
    beta3_deg: float # relative flow angle at rotor exit (magnitude)
    # pressure-loss coefficients
    Y_N: float
    Y_R: float
    # static pressures (assumed set by caller / solver)
    P2: float
    P3: float
    cp: Optional[float] = None  # defaults to gamma*R/(gamma-1)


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
    eta_tt: float # zeta-based formula (Dixon form)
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
