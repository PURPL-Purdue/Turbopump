"""Pointwise inviscid flux kernels (pure tensor math, torch.compile-friendly).

All functions take face-batched tensors:  W [n,6] primitive, n [n,2] unit normal,
and return a flux per unit face area [n,6] (rho, rho u, rho v, rho E, rho k, rho omega).
k and omega are advected passively with the upwinded mass flux.
"""
from __future__ import annotations

import torch


def phys_flux(W: torch.Tensor, n: torch.Tensor, gamma: float) -> torch.Tensor:
    rho, u, v, p, k, w = W.unbind(-1)
    nx, ny = n.unbind(-1)
    un = u * nx + v * ny
    E = p / (gamma - 1.0) + 0.5 * rho * (u * u + v * v)
    m = rho * un
    return torch.stack([m, m * u + p * nx, m * v + p * ny, (E + p) * un, m * k, m * w], -1)


def cons_flux(U: torch.Tensor, n: torch.Tensor, gamma: float) -> torch.Tensor:
    """Flux from conservative variables (used by the matrix-free implicit solver).
    No square roots / clamps, so it is safe to evaluate on trial states U+dU."""
    rho, mx, my, rE, rk, rw = U.unbind(-1)
    nx, ny = n.unbind(-1)
    u, v = mx / rho, my / rho
    p = (gamma - 1.0) * (rE - 0.5 * rho * (u * u + v * v))
    un = u * nx + v * ny
    return torch.stack([rho * un, mx * un + p * nx, my * un + p * ny, (rE + p) * un, rk * un, rw * un], -1)


def rusanov(WL, WR, n, gamma):
    FL, FR = phys_flux(WL, n, gamma), phys_flux(WR, n, gamma)
    nx, ny = n.unbind(-1)
    unL = WL[:, 1] * nx + WL[:, 2] * ny
    unR = WR[:, 1] * nx + WR[:, 2] * ny
    aL = torch.sqrt(gamma * WL[:, 3] / WL[:, 0])
    aR = torch.sqrt(gamma * WR[:, 3] / WR[:, 0])
    lam = torch.maximum(unL.abs() + aL, unR.abs() + aR)[:, None]
    UL = _cons(WL, gamma)
    UR = _cons(WR, gamma)
    return 0.5 * (FL + FR) - 0.5 * lam * (UR - UL)


def _cons(W, gamma):
    rho, u, v, p, k, w = W.unbind(-1)
    E = p / (gamma - 1.0) + 0.5 * rho * (u * u + v * v)
    return torch.stack([rho, rho * u, rho * v, E, rho * k, rho * w], -1)


def hllc(WL: torch.Tensor, WR: torch.Tensor, n: torch.Tensor, gamma: float) -> torch.Tensor:
    rL, uL, vL, pL, kL, wL = WL.unbind(-1)
    rR, uR, vR, pR, kR, wR = WR.unbind(-1)
    nx, ny = n.unbind(-1)
    unL, unR = uL * nx + vL * ny, uR * nx + vR * ny
    aL, aR = torch.sqrt(gamma * pL / rL), torch.sqrt(gamma * pR / rR)
    EL = pL / (gamma - 1.0) + 0.5 * rL * (uL * uL + vL * vL)
    ER = pR / (gamma - 1.0) + 0.5 * rR * (uR * uR + vR * vR)
    HL, HR = (EL + pL) / rL, (ER + pR) / rR

    # Roe-averaged wave-speed estimates (Einfeldt)
    sL, sR = torch.sqrt(rL), torch.sqrt(rR)
    wl = sL / (sL + sR)
    wr = 1.0 - wl
    ur, vr, Hr = wl * uL + wr * uR, wl * vL + wr * vR, wl * HL + wr * HR
    ar = torch.sqrt(((gamma - 1.0) * (Hr - 0.5 * (ur * ur + vr * vr))).clamp(min=1e-12))
    unr = ur * nx + vr * ny
    SL = torch.minimum(unL - aL, unr - ar)
    SR = torch.maximum(unR + aR, unr + ar)

    dL, dR = rL * (SL - unL), rR * (SR - unR)
    Sm = (pR - pL + unL * dL - unR * dR) / (dL - dR)

    FL = torch.stack([rL * unL, rL * unL * uL + pL * nx, rL * unL * vL + pL * ny, (EL + pL) * unL], -1)
    FR = torch.stack([rR * unR, rR * unR * uR + pR * nx, rR * unR * vR + pR * ny, (ER + pR) * unR], -1)

    def star(r, u, v, p, E, un, S):
        f = r * (S - un) / (S - Sm)
        return torch.stack([f, f * (u + (Sm - un) * nx), f * (v + (Sm - un) * ny),
                            f * (E / r + (Sm - un) * (Sm + p / (r * (S - un))))], -1)

    UL = torch.stack([rL, rL * uL, rL * vL, EL], -1)
    UR = torch.stack([rR, rR * uR, rR * vR, ER], -1)
    FsL = FL + SL[:, None] * (star(rL, uL, vL, pL, EL, unL, SL) - UL)
    FsR = FR + SR[:, None] * (star(rR, uR, vR, pR, ER, unR, SR) - UR)

    F = torch.where((SL >= 0)[:, None], FL,
         torch.where((Sm >= 0)[:, None], FsL,
          torch.where((SR > 0)[:, None], FsR, FR)))
    m = F[:, 0]
    kk = torch.where(m >= 0, kL, kR)
    ww = torch.where(m >= 0, wL, wR)
    return torch.cat([F, (m * kk)[:, None], (m * ww)[:, None]], -1)


FLUXES = {"hllc": hllc, "rusanov": rusanov}
