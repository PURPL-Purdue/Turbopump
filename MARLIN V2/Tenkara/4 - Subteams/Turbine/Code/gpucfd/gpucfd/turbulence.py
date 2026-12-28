"""Menter k-omega SST (2003) closure -- cell-centred pieces.

Everything here is pointwise tensor math (no mesh topology), so the same
functions serve steady and transient solves.
"""
from __future__ import annotations

import torch

BETA_STAR = 0.09
A1 = 0.31
KAPPA = 0.41
SIG_K1, SIG_K2 = 0.85, 1.0
SIG_W1, SIG_W2 = 0.5, 0.856
BETA1, BETA2 = 0.075, 0.0828
GAMMA1 = BETA1 / BETA_STAR - SIG_W1 * KAPPA ** 2 / BETA_STAR ** 0.5
GAMMA2 = BETA2 / BETA_STAR - SIG_W2 * KAPPA ** 2 / BETA_STAR ** 0.5


def sst_freestream(U_ref: float, rho: float, mu: float, Tu: float = 0.01, mu_ratio: float = 10.0):
    """k, omega for a given turbulence intensity Tu and mu_t/mu ratio."""
    k = 1.5 * (Tu * U_ref) ** 2
    omega = rho * k / (mu * mu_ratio)
    return k, omega


def sst_cell(W, mu, grad, d):
    """Return (mut, F1, source[nc,2], srcdiag[nc,2]).

    W    [nc,6] primitive       mu [nc] laminar viscosity
    grad [nc,7,2] gradients of [rho,u,v,p,k,omega,T]      d [nc] wall distance
    """
    rho, k, w = W[:, 0], W[:, 4].clamp(min=0.0), W[:, 5]
    ux, uy = grad[:, 1, 0], grad[:, 1, 1]
    vx, vy = grad[:, 2, 0], grad[:, 2, 1]
    gk, gw = grad[:, 4, :], grad[:, 5, :]
    S2 = 2.0 * (ux * ux + vy * vy) + (uy + vx) ** 2
    S = torch.sqrt(S2.clamp(min=1e-30))
    div = ux + vy
    nu = mu / rho
    d = d.clamp(min=1e-12)
    dkdw = (gk * gw).sum(-1)

    CD = (2.0 * rho * SIG_W2 * dkdw / w).clamp(min=1e-10)
    sk = torch.sqrt(k)
    arg1 = torch.minimum(torch.maximum(sk / (BETA_STAR * w * d), 500.0 * nu / (d * d * w)),
                         4.0 * rho * SIG_W2 * k / (CD * d * d))
    F1 = torch.tanh(arg1 ** 4)
    arg2 = torch.maximum(2.0 * sk / (BETA_STAR * w * d), 500.0 * nu / (d * d * w))
    F2 = torch.tanh(arg2 ** 2)

    mut = rho * A1 * k / torch.maximum(A1 * w, S * F2)

    gam = F1 * GAMMA1 + (1.0 - F1) * GAMMA2
    beta = F1 * BETA1 + (1.0 - F1) * BETA2
    Pk = (mut * (S2 - (2.0 / 3.0) * div * div) - (2.0 / 3.0) * rho * k * div)
    Pk = torch.minimum(Pk, 10.0 * BETA_STAR * rho * k * w).clamp(min=0.0)

    src_k = Pk - BETA_STAR * rho * k * w
    src_w = (gam * rho * Pk / mut.clamp(min=1e-30)
             - beta * rho * w * w
             + 2.0 * (1.0 - F1) * rho * SIG_W2 * dkdw / w)
    source = torch.stack([src_k, src_w], -1)
    diag = torch.stack([BETA_STAR * w, 2.0 * beta * w], -1)
    return mut, F1, source, diag


def blend_sigmas(F1):
    return F1 * SIG_K1 + (1.0 - F1) * SIG_K2, F1 * SIG_W1 + (1.0 - F1) * SIG_W2
