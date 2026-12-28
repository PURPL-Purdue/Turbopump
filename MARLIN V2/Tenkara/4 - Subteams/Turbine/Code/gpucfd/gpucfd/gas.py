"""Ideal-gas model, Sutherland viscosity, and primitive/conservative conversions.

State layout used everywhere (2D, 6 variables per cell):
    conservative U = [rho, rho*u, rho*v, rho*E, rho*k, rho*omega]
    primitive    W = [rho, u,     v,     p,     k,     omega    ]
E is the *mean-flow* total energy  e + 0.5|V|^2  (k is NOT folded into E).
"""
from __future__ import annotations

from dataclasses import dataclass

import torch


@dataclass
class Gas:
    gamma: float = 1.4
    R: float = 287.05
    Pr: float = 0.71
    Pr_t: float = 0.9
    mu_ref: float = 1.716e-5   # Sutherland
    T_ref: float = 273.15
    S: float = 110.4
    p_floor: float = 1.0       # Pa
    rho_floor: float = 1e-6    # kg/m^3

    @property
    def cp(self) -> float:
        return self.gamma * self.R / (self.gamma - 1.0)

    def mu(self, T: torch.Tensor) -> torch.Tensor:
        return self.mu_ref * (T / self.T_ref) ** 1.5 * (self.T_ref + self.S) / (T + self.S)

    def cons_to_prim(self, U: torch.Tensor) -> torch.Tensor:
        rho = U[:, 0].clamp(min=self.rho_floor)
        u = U[:, 1] / rho
        v = U[:, 2] / rho
        p = ((self.gamma - 1.0) * (U[:, 3] - 0.5 * rho * (u * u + v * v))).clamp(min=self.p_floor)
        k = U[:, 4] / rho
        w = U[:, 5] / rho
        return torch.stack([rho, u, v, p, k, w], dim=1)

    def prim_to_cons(self, W: torch.Tensor) -> torch.Tensor:
        rho, u, v, p, k, w = W.unbind(-1)
        E = p / ((self.gamma - 1.0) * rho) + 0.5 * (u * u + v * v)
        return torch.stack([rho, rho * u, rho * v, rho * E, rho * k, rho * w], dim=-1)

    def sound_speed(self, p, rho):
        return torch.sqrt(self.gamma * p / rho)

    # ---- isentropic helpers (used for BC / initialisation) ----
    def static_from_total(self, p0: float, T0: float, M: float):
        f = 1.0 + 0.5 * (self.gamma - 1.0) * M * M
        T = T0 / f
        p = p0 * f ** (-self.gamma / (self.gamma - 1.0))
        return p, T

    def mach_from_pressure_ratio(self, p_over_p0: float) -> float:
        g = self.gamma
        r = min(max(p_over_p0, 1e-6), 1.0)
        return float(((2.0 / (g - 1.0)) * (r ** (-(g - 1.0) / g) - 1.0)) ** 0.5)
