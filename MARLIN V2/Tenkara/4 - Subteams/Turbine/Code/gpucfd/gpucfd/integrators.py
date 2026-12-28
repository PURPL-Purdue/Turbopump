"""Time integration. Every scheme below calls the same SpatialOperator.rhs().

  * `steady`       : local pseudo-time backward Euler, matrix-free Jacobi inner solve
  * `dual_time`    : physical BDF1/BDF2 + the same implicit pseudo-time inner loop
  * `ssp_rk3`      : explicit, global dt (good for supersonic/acoustic-resolved transients,
                     and as a reference to validate the implicit path)

Implicit inner solve (matrix-free, GPU friendly)
------------------------------------------------
Linearised backward Euler, with the numerical flux linearised as
    dF_f ~ 0.5 [ A_P dU_P + A_N dU_N ].n + 0.5 lam (dU_P - dU_N)
and the neighbour contribution evaluated *exactly* as F(U_N + dU_N) - F(U_N)
(no Jacobian is ever formed). The diagonal is the scalar spectral radius
(+ viscous diffusivity + SST destruction Jacobians); the system is solved with a few
Jacobi sweeps. Because the diagonal is dominant the sweeps converge for any dt.
This is the data-parallel analogue of matrix-free LU-SGS.
"""
from __future__ import annotations

import math
import time

import torch

from .fluxes import cons_flux


class ImplicitSolver:
    def __init__(self, op, sweeps: int = 6, limit_update: bool = True, implicit_bc: bool = True):
        self.op, self.sweeps, self.limit_update = op, sweeps, limit_update
        self.implicit_bc = implicit_bc

    @torch.no_grad()
    def solve(self, U, rhs_eff, inv_dt, sd):
        """Solve (V*inv_dt + L) dU = V*rhs_eff.  inv_dt: [nc,1] (1/pseudo-dt + BDF coeff)."""
        op = self.op
        nfi, gam = op.nfi, op.gas.gamma
        V = op.vol[:, None]
        lam, Dv = sd["lam"], sd["Dv"]
        S_pad = torch.cat([op.S, op.S.new_zeros(1)])
        diag = V * inv_dt + 0.5 * op.gather_cells((lam * S_pad)[:, None]) \
            + op.gather_cells((Dv)[:, None]) + V * op.src_diag
        # block diagonal: scalar part + implicit boundary-flux Jacobians (6x6 per boundary face)
        Dblk = torch.diag_embed(diag)
        if self.implicit_bc:
            Jb = op.boundary_jacobian(U)
            Dblk.index_add_(0, op.b_owner, Jb)
        Dinv = torch.linalg.inv(Dblk)
        o, nb = op.owner[:nfi], op.nbr[:nfi]
        n, S = op.n[:nfi], op.S[:nfi, None]
        lam_i, Dv_i = lam[:nfi, None], Dv[:nfi, None]
        UP, UN = U[o], U[nb]
        FP0, FN0 = cons_flux(UP, n, gam), cons_flux(UN, n, gam)
        mo = (op.csign > 0).to(U.dtype)[..., None]
        mn = (op.csign < 0).to(U.dtype)[..., None]
        base = V * rhs_eff
        dU = torch.einsum('cij,cj->ci', Dinv, base)
        Eo = torch.zeros(op.nf + 1, 6, device=U.device, dtype=U.dtype)
        En = torch.zeros_like(Eo)
        for _ in range(self.sweeps):
            dP, dN = dU[o], dU[nb]
            A = cons_flux(UP + dP, n, gam) - FP0
            B = cons_flux(UN + dN, n, gam) - FN0
            Eo[:nfi] = -0.5 * S * (B - lam_i * dN) + Dv_i * dN
            En[:nfi] = -0.5 * S * (-A - lam_i * dP) + Dv_i * dP
            off = (Eo[op.cf] * mo + En[op.cf] * mn).sum(1)
            dU = torch.einsum('cij,cj->ci', Dinv, base + off)
        return dU

    @torch.no_grad()
    def advance(self, U, dU):
        """Positivity-preserving under-relaxation, then apply."""
        g = self.op.gas
        alpha = torch.ones(U.shape[0], 1, device=U.device, dtype=U.dtype)
        if self.limit_update:
            for _ in range(6):
                Un = U + alpha * dU
                rho = Un[:, 0]
                p = (g.gamma - 1.0) * (Un[:, 3] - 0.5 * (Un[:, 1] ** 2 + Un[:, 2] ** 2) / rho)
                p0 = (g.gamma - 1.0) * (U[:, 3] - 0.5 * (U[:, 1] ** 2 + U[:, 2] ** 2) / U[:, 0])
                ok = (rho > 0.5 * U[:, 0]) & (p > 0.3 * p0) & (rho < 2.0 * U[:, 0])
                alpha = torch.where(ok[:, None], alpha, 0.5 * alpha)
        return self.op.apply_floors(U + alpha * dU)


def _residual_norms(op, rhs):
    # density / energy residual, RMS of dU/dt scaled by a global reference
    return torch.sqrt((rhs[:, [0, 3]] ** 2).mean(0))


def steady(op, U, n_iter=2000, cfl_start=1.0, cfl_max=50.0, cfl_ramp_iters=300,
           sweeps=6, tol_drop=4.0, print_every=50, callback=None, t_bc=0.0):
    """Local-time-step implicit march to steady state. Returns (U, history)."""
    imp = ImplicitSolver(op, sweeps)
    hist, r0 = [], None
    t0 = time.time()
    for it in range(1, n_iter + 1):
        cfl = cfl_start * (cfl_max / cfl_start) ** min(1.0, it / max(1, cfl_ramp_iters))
        rhs = op.rhs(U, t_bc)
        sd = op.spectral_data(U)
        dtau = cfl * op.vol / sd["Lam"]
        inv_dt = (1.0 / dtau)[:, None]
        dU = imp.solve(U, rhs, inv_dt, sd)
        U = imp.advance(U, dU)
        r = _residual_norms(op, rhs)
        # normalise by the largest residual seen so far (a uniform initial field has ~0 residual)
        r0 = r.clone().clamp(min=1e-300) if r0 is None else torch.maximum(r0, r)
        rel = (r / r0).tolist()
        hist.append(rel)
        if callback:
            callback(it, U, rel)
        if print_every and (it % print_every == 0 or it == 1):
            print(f"[steady] it {it:6d}  CFL {cfl:7.2f}  log10 res(rho,E) = "
                  f"{math.log10(max(rel[0],1e-300)):6.2f} {math.log10(max(rel[1],1e-300)):6.2f}  "
                  f"({time.time()-t0:.1f}s)")
        if not math.isfinite(rel[0]):
            raise FloatingPointError(f"Residual became non-finite at iteration {it}")
        if max(rel) < 10.0 ** (-tol_drop):
            print(f"[steady] converged (> {tol_drop} orders) at it {it}")
            break
    return U, hist


def dual_time(op, U, dt, n_steps, inner=20, cfl_pseudo=20.0, sweeps=6, bdf=2,
              inner_tol=1e-3, t0=0.0, callback=None, print_every=1):
    """Physical-time implicit BDF1/2 with pseudo-time sub-iterations."""
    imp = ImplicitSolver(op, sweeps)
    Un, Unm1 = U.clone(), U.clone()
    t = t0
    for step in range(1, n_steps + 1):
        t += dt
        use2 = bdf == 2 and step > 1
        coeff = (1.5 if use2 else 1.0) / dt
        U = Un.clone() if not use2 else 2.0 * Un - Unm1
        rr0 = None
        for k in range(inner):
            rhs = op.rhs(U, t)
            tdt = (3.0 * U - 4.0 * Un + Unm1) / (2.0 * dt) if use2 else (U - Un) / dt
            rhs_eff = rhs - tdt
            sd = op.spectral_data(U)
            dtau = cfl_pseudo * op.vol / sd["Lam"]
            inv_dt = (1.0 / dtau + coeff)[:, None]
            dU = imp.solve(U, rhs_eff, inv_dt, sd)
            U = imp.advance(U, dU)
            rr = torch.sqrt((rhs_eff[:, 0] ** 2).mean()).item()
            rr0 = rr if rr0 is None else rr0
            if rr0 == 0 or rr / rr0 < inner_tol:
                break
        Unm1, Un = Un, U
        if callback:
            callback(step, t, U)
        if print_every and step % print_every == 0:
            print(f"[dual-time] step {step:5d}  t = {t:.6e}  inner {k+1:3d}  res drop {rr/max(rr0,1e-300):.2e}")
    return U, t


def stable_dt_explicit(op, U, cfl=0.8):
    op.rhs(U)
    sd = op.spectral_data(U)
    Lam = sd["Lam"] + op.gather_cells(sd["Dv"][:, None])[:, 0]
    return (cfl * op.vol / Lam).min().item()


def ssp_rk3(op, U, dt, n_steps, t0=0.0, callback=None, print_every=100):
    t = t0
    for step in range(1, n_steps + 1):
        U1 = op.apply_floors(U + dt * op.rhs(U, t))
        U2 = op.apply_floors(0.75 * U + 0.25 * (U1 + dt * op.rhs(U1, t + dt)))
        U = op.apply_floors((U + 2.0 * (U2 + dt * op.rhs(U2, t + 0.5 * dt))) / 3.0)
        t += dt
        if callback:
            callback(step, t, U)
        if print_every and step % print_every == 0:
            print(f"[rk3] step {step:6d}  t = {t:.6e}")
    return U, t
