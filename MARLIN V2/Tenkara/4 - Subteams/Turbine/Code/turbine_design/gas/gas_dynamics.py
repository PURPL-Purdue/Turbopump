"""
Gas Properties
Author: Amanjyoti Mridha
"""

from CoolProp.CoolProp import PropsSI
from abc import ABC, abstractmethod
from ..types import _Num

R_UNIVERSAL = 8.314462618  # J/(mol*K)

class Gas(ABC):
    @abstractmethod
    def get_properties(self, T: _Num, P: _Num) -> dict:
        pass

    @abstractmethod
    def get_density(self, T: _Num, P: _Num) -> _Num:
        pass

    @abstractmethod
    def get_specific_heat(self, T: _Num, P: _Num) -> _Num:
        pass

    @abstractmethod
    def get_dynamic_viscosity(self, T: _Num, P: _Num) -> _Num:
        pass

    @abstractmethod
    def get_thermal_conductivity(self, T: _Num, P: _Num) -> _Num:
        pass

    @abstractmethod
    def get_gamma(self, T: _Num, P: _Num) -> _Num:
        pass

    @abstractmethod
    def get_molecular_weight(self) -> _Num:
        pass

    @abstractmethod
    def get_specific_gas_constant(self) -> _Num:
        pass

    @abstractmethod
    def get_enthalpy(self, T: _Num, P: _Num) -> _Num:
        pass

    @abstractmethod
    def get_temperature_from_enthalpy(self, h: _Num, P: _Num) -> _Num:
        pass

class Air(Gas):
    def __init__(self) -> None:
        super().__init__()
    
    def get_properties(self, T, P):
        cp = PropsSI("C", "T", T, "P", P, "Air")
        cv = PropsSI("CVMASS", "T", T, "P", P, "Air")
        M = PropsSI("M", "Air")
    
        return {
            "rho": PropsSI("D", "T", T, "P", P, "Air"),
            "cp": cp,
            "cv": cv,
            "mu": PropsSI("V", "T", T, "P", P, "Air"),
            "k": PropsSI("L", "T", T, "P", P, "Air"),
            "gamma": cp / cv,
            "R": R_UNIVERSAL / M,
            "M": M
        }

    def get_density(self, T, P):
        return PropsSI("D", "T", T, "P", P, "Air")

    def get_specific_heat(self, T, P):
        return PropsSI("C", "T", T, "P", P, "Air")

    def get_dynamic_viscosity(self, T, P):
        return PropsSI("V", "T", T, "P", P, "Air")
    
    def sutherland_mu(self, T):
        return 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)

    def get_thermal_conductivity(self, T, P):
        return PropsSI("L", "T", T, "P", P, "Air")

    def get_gamma(self, T, P):
        cp = PropsSI("C", "T", T, "P", P, "Air")
        cv = PropsSI("CVMASS", "T", T, "P", P, "Air")
        return cp / cv

    def get_specific_gas_constant(self):
        return R_UNIVERSAL / PropsSI("M", "Air")

    def get_molecular_weight(self):
        return PropsSI("M", "Air")

    def get_enthalpy(self, T, P):
        return PropsSI("H", "T", T, "P", P, "Air")

    def get_temperature_from_enthalpy(self, h, P):
        # Use CoolProp to find temperature from enthalpy and pressure
        return PropsSI("T", "H", h, "P", P, "Air")