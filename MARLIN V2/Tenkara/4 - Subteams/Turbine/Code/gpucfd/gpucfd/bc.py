"""Boundary conditions.

Every BC maps the (reconstructed) interior primitive state at its faces to a
*boundary face state* Wb [nb,6]. The operator then uses Wb for
  * the inviscid flux  (physical flux F(Wb) or, if `riemann=True`, Riemann(WL, Wb)),
  * viscous face values / gradients.
Walls (`is_wall=True`) override the inviscid flux with the pressure-only wall flux.

Periodicity is NOT a BC: it is resolved in the mesh topology (see mesh.py).

To add a new BC (e.g. a sliding-mesh interface) subclass `BC` and implement
`state()`; `ExternalState` is the hook for donor-supplied data.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Optional

import torch

from . import turbulence as tb


@dataclass
class BCContext:
    gas: object
    y1: Optional[torch.Tensor] = None     # first-cell wall distance for these faces
    t: float = 0.0


class BC:
    is_wall = False
    riemann = False

    def state(self, WL: torch.Tensor, n: torch.Tensor, ctx: BCContext) -> torch.Tensor:
        raise NotImplementedError


class Wall(BC):
    """No-slip (or slip) wall. T_wall=None -> adiabatic. `velocity` allows a moving
    wall (e.g. rotor-frame hub/casing). Low-Re SST wall: k=0, omega=10*6nu/(beta1 y1^2)."""
    is_wall = True

    def __init__(self, kind: str = "noslip", T_wall: Optional[float] = None, velocity=(0.0, 0.0)):
        assert kind in ("noslip", "slip")
        self.kind, self.T_wall, self.velocity = kind, T_wall, velocity

    def state(self, WL, n, ctx):
        g = ctx.gas
        rho, p = WL[:, 0], WL[:, 3]
        T_L = p / (rho * g.R)
        T = T_L if self.T_wall is None else torch.full_like(T_L, self.T_wall)
        rho_b = p / (g.R * T)
        Wb = WL.clone()
        Wb[:, 0] = rho_b
        if self.kind == "noslip":
            Wb[:, 1] = self.velocity[0]
            Wb[:, 2] = self.velocity[1]
            Wb[:, 4] = 0.0
            nu = g.mu(T) / rho_b
            Wb[:, 5] = 10.0 * 6.0 * nu / (tb.BETA1 * ctx.y1 ** 2)
        else:
            un = WL[:, 1] * n[:, 0] + WL[:, 2] * n[:, 1]
            Wb[:, 1] = WL[:, 1] - un * n[:, 0]
            Wb[:, 2] = WL[:, 2] - un * n[:, 1]
        return Wb


class SubsonicInlet(BC):
    """Total pressure / total temperature / flow angle inlet (static p from interior).
    angle_deg is measured from +x towards +y. k/omega are fixed."""

    def __init__(self, p0, T0, angle_deg=0.0, k=1e-3, omega=1.0):
        self.p0, self.T0, self.angle = p0, T0, math.radians(angle_deg)
        self.k, self.omega = k, omega

    def state(self, WL, n, ctx):
        g = ctx.gas
        p = WL[:, 3].clamp(max=0.9999 * self.p0)
        T = self.T0 * (p / self.p0) ** ((g.gamma - 1.0) / g.gamma)
        speed = torch.sqrt(2.0 * g.cp * (self.T0 - T))
        Wb = torch.empty_like(WL)
        Wb[:, 0] = p / (g.R * T)
        Wb[:, 1] = speed * math.cos(self.angle)
        Wb[:, 2] = speed * math.sin(self.angle)
        Wb[:, 3] = p
        Wb[:, 4] = self.k
        Wb[:, 5] = self.omega
        return Wb


class SupersonicInlet(BC):
    """Fully specified inflow state (rho,u,v,p,k,omega)."""

    def __init__(self, rho, u, v, p, k=1e-3, omega=1.0):
        self.W = (rho, u, v, p, k, omega)

    def state(self, WL, n, ctx):
        return torch.tensor(self.W, dtype=WL.dtype, device=WL.device).expand_as(WL).clone()


class PressureOutlet(BC):
    """Static back-pressure outlet. Switches to full extrapolation when the face-normal
    flow is supersonic. `p` can be changed between iterations (back-pressure ramping)."""

    def __init__(self, p):
        self.p = p

    def state(self, WL, n, ctx):
        g = ctx.gas
        a = torch.sqrt(g.gamma * WL[:, 3] / WL[:, 0])
        un = WL[:, 1] * n[:, 0] + WL[:, 2] * n[:, 1]
        sup = un >= a
        pb = torch.where(sup, WL[:, 3], torch.full_like(a, float(self.p)))
        Wb = WL.clone()
        Wb[:, 0] = WL[:, 0] * (pb / WL[:, 3]) ** (1.0 / g.gamma)     # isentropic density
        Wb[:, 3] = pb
        return Wb


class Extrapolate(BC):
    """Zero-gradient (use only where the flow is supersonic outward)."""

    def state(self, WL, n, ctx):
        return WL.clone()


class ExternalState(BC):
    """Hook for sliding-mesh / coupled-domain interfaces: the donor domain writes
    interpolated (and frame-transformed) primitive states into `self.W_ghost`
    [n_faces,6] before every residual evaluation; the flux is Riemann(WL, W_ghost)."""
    riemann = True

    def __init__(self, W_ghost: Optional[torch.Tensor] = None):
        self.W_ghost = W_ghost

    def state(self, WL, n, ctx):
        return WL.clone() if self.W_ghost is None else self.W_ghost
