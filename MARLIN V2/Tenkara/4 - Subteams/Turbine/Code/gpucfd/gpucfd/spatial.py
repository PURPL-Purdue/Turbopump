"""Shared spatial operator.

    rhs = SpatialOperator.rhs(U, t)   ==  dU/dt  (per unit volume)

is the ONLY place where the physics/discretisation lives. Steady solvers
(local pseudo-time + implicit), dual-time transient solvers and explicit RK
all call exactly this function; they differ only in how they march in time.

Discretisation: cell-centred finite volume on mixed tri/quad meshes,
weighted least-squares gradients, Venkatakrishnan limiter, HLLC (or Rusanov)
inviscid flux, thin-layer-free full viscous flux with edge-corrected face
gradients, Menter SST (2003) source terms.

GPU layout: all cell sums are gathers over a padded [nc,4] face table (no atomics),
so results are deterministic and kernels are simple to fuse (torch.compile / Triton).
"""
from __future__ import annotations

import torch

from . import fluxes, turbulence as tb
from .bc import BC, BCContext
from .gas import Gas
from .mesh import Mesh


class SpatialOperator:
    def __init__(self, mesh: Mesh, gas: Gas, bcs: dict, model: str = "sst",
                 device="cuda", dtype=torch.float64, flux: str = "hllc",
                 second_order: bool = True, limiter_K: float = 0.05,
                 turb_first_order: bool = True, compile_fluxes: bool = False):
        assert model in ("euler", "laminar", "sst")
        self.mesh, self.gas, self.model = mesh, gas, model
        self.device = torch.device(device if (device != "cuda" or torch.cuda.is_available()) else "cpu")
        self.dtype = dtype
        self.second_order, self.K = second_order, limiter_K
        self.turb_first_order = turb_first_order
        self.viscous = model != "euler"
        self.turb = model == "sst"
        self.riemann = fluxes.FLUXES[flux]
        if compile_fluxes:
            self.riemann = torch.compile(self.riemann)

        f = dict(device=self.device, dtype=dtype)
        i = dict(device=self.device, dtype=torch.long)
        m = mesh
        T = lambda a, kw=f: torch.as_tensor(a, **kw)
        self.nc, self.nf, self.nfi = m.nc, m.nf, m.nfi
        self.nbf = m.nf - m.nfi
        self.vol = T(m.vol)
        self.owner, self.nbr = T(m.f_owner, i), T(m.f_nbr, i)
        self.oslot, self.nslot = T(m.f_oslot, i), T(m.f_nslot, i)
        self.n, self.S = T(m.f_n), T(m.f_S)
        self.cf, self.csign = T(m.cf, i), T(m.csign, f)
        self.nbr_ext = T(m.nbr_ext, i)
        self.cell_dx = T(m.cell_dx)
        # LSQ: weights 1/|dx|^2 (0 on pad slots) and inverse 2x2 normal matrix
        dx = T(m.lsq_dx)
        d2 = (dx * dx).sum(-1)
        self.lsq_w = torch.where(self.csign != 0, 1.0 / d2.clamp(min=1e-300), torch.zeros_like(d2))
        self.lsq_dx = dx
        A = torch.einsum("cm,cmi,cmj->cij", self.lsq_w, dx, dx)
        det = A[:, 0, 0] * A[:, 1, 1] - A[:, 0, 1] * A[:, 1, 0]
        self.Ainv = torch.stack([torch.stack([A[:, 1, 1], -A[:, 0, 1]], -1),
                                 torch.stack([-A[:, 1, 0], A[:, 0, 0]], -1)], -2) / det[:, None, None]
        # face distance vectors for the viscous flux
        nbr_img = T(m.xc)[self.nbr.clamp(min=0)] + T(m.f_shift)
        xR = torch.where((torch.arange(m.nf, device=self.device) < m.nfi)[:, None], nbr_img, T(m.f_xf))
        xL = T(m.xc)[self.owner]
        dvec = xR - xL
        self.fdist = dvec.norm(dim=1)
        self.fe = dvec / self.fdist[:, None]
        self.fw = torch.where(torch.arange(m.nf, device=self.device) < m.nfi,
                              torch.full((m.nf,), 0.5, **f), torch.ones(m.nf, **f))
        self.gR_idx = torch.where(torch.arange(m.nf, device=self.device) < m.nfi, self.nbr, self.owner)
        self.qR_idx = torch.where(torch.arange(m.nf, device=self.device) < m.nfi, self.nbr,
                                  self.nc + torch.arange(m.nf, device=self.device) - m.nfi)

        # boundary groups -> BC objects
        self.groups = []
        missing = [g.name for g in m.groups if g.name not in bcs]
        if missing:
            raise KeyError(f"No BC supplied for mesh groups {missing}")
        xcT = T(m.xc)
        for g in m.groups:
            sl = slice(g.start - m.nfi, g.end - m.nfi)
            fs = slice(g.start, g.end)
            y1 = ((T(m.f_xf)[fs] - xcT[self.owner[fs]]) * self.n[fs]).sum(-1).abs()
            self.groups.append(dict(name=g.name, sl=sl, fs=fs, bc=bcs[g.name],
                                    ctx=BCContext(gas, y1)))
        self.b_owner = self.owner[m.nfi:]
        self.b_n = self.n[m.nfi:]
        self.b_is_wall = torch.zeros(self.nbf, dtype=torch.bool, device=self.device)
        for g in self.groups:
            if g["bc"].is_wall:
                self.b_is_wall[g["sl"]] = True

        # wall distance (SST)
        self.wall_dist = None
        if self.turb:
            self.wall_dist = self._wall_distance()
        self.aux = {}

    # ------------------------------------------------------------------
    def _wall_distance(self):
        m = self.mesh
        segs = [(m.f_p0[g.start:g.end], m.f_p1[g.start:g.end])
                for g, gd in zip(m.groups, self.groups) if gd["bc"].is_wall]
        if not segs:
            raise ValueError("SST model needs at least one wall boundary group.")
        a = torch.as_tensor(__import__("numpy").concatenate([s[0] for s in segs]), device=self.device, dtype=torch.float64)
        b = torch.as_tensor(__import__("numpy").concatenate([s[1] for s in segs]), device=self.device, dtype=torch.float64)
        ab = b - a
        L2 = (ab * ab).sum(-1).clamp(min=1e-300)
        P = torch.as_tensor(m.xc, device=self.device, dtype=torch.float64)
        out = torch.empty(self.nc, device=self.device, dtype=torch.float64)
        chunk = max(1, int(2e7 // len(a)))
        for s in range(0, self.nc, chunk):
            p = P[s:s + chunk, None, :]
            t = (((p - a) * ab).sum(-1) / L2).clamp(0.0, 1.0)
            q = a + t[..., None] * ab
            out[s:s + chunk] = ((p - q) ** 2).sum(-1).min(dim=1).values.sqrt()
        return out.to(self.dtype)

    # ------------------------------------------------------------------
    def initial_state(self, rho, u, v, p, k=1e-3, omega=1.0) -> torch.Tensor:
        W = torch.tensor([rho, u, v, p, k, omega], device=self.device, dtype=self.dtype)
        return self.gas.prim_to_cons(W.expand(self.nc, 6).clone())

    def apply_floors(self, U, k_floor=1e-12, w_floor=1e-3):
        U[:, 4] = torch.maximum(U[:, 4], U[:, 0] * k_floor)
        U[:, 5] = torch.maximum(U[:, 5], U[:, 0] * w_floor)
        return U

    def _bc_states(self, WLb, t):
        Wb = torch.empty_like(WLb)
        for g in self.groups:
            g["ctx"].t = t
            Wb[g["sl"]] = g["bc"].state(WLb[g["sl"]], self.b_n[g["sl"]], g["ctx"])
        return Wb

    def _boundary_flux(self, WLb, Wb):
        gam = self.gas.gamma
        Fb = torch.empty_like(WLb)
        for g in self.groups:
            sl, bc = g["sl"], g["bc"]
            n = self.b_n[sl]
            if bc.is_wall:
                vw = torch.tensor(bc.velocity, device=self.device, dtype=self.dtype)
                p = WLb[sl, 3]
                z = torch.zeros_like(p)
                Fb[sl] = torch.stack([z, p * n[:, 0], p * n[:, 1], p * (n * vw).sum(-1), z, z], -1)
            elif bc.riemann:
                Fb[sl] = self.riemann(WLb[sl], Wb[sl], n, gam)
            else:
                Fb[sl] = fluxes.phys_flux(Wb[sl], n, gam)
        return Fb

    # ------------------------------------------------------------------
    @torch.no_grad()
    def rhs(self, U: torch.Tensor, t: float = 0.0) -> torch.Tensor:
        g, gam = self.gas, self.gas.gamma
        nc, nfi, nf, M = self.nc, self.nfi, self.nf, self.cf.shape[1]
        W = g.cons_to_prim(U)
        T = W[:, 3] / (W[:, 0] * g.R)
        Q = torch.cat([W, T[:, None]], 1)                        # [nc,7]

        # ---- boundary states from cell-centred data (for gradients/limiter) ----
        Wb0 = self._bc_states(W[self.b_owner], t)
        Tb0 = Wb0[:, 3] / (Wb0[:, 0] * g.R)
        Qext = torch.cat([Q, torch.cat([Wb0, Tb0[:, None]], 1)], 0)

        # ---- LSQ gradients ----
        dQ = Qext[self.nbr_ext] - Q[:, None, :]                  # [nc,M,7]
        b = torch.einsum("cmv,cmj->cvj", self.lsq_w[..., None] * dQ, self.lsq_dx)
        grad = torch.einsum("cij,cvj->cvi", self.Ainv, b)        # [nc,7,2]

        mu = g.mu(T) if self.viscous else torch.zeros_like(T)
        mut = torch.zeros_like(T)
        F1 = torch.ones_like(T)
        src = torch.zeros_like(U)
        self.src_diag = torch.zeros_like(U)
        if self.turb:
            mut, F1, s2, d2 = tb.sst_cell(W, mu, grad, self.wall_dist)
            src[:, 4:] = s2
            self.src_diag[:, 4:] = d2

        # ---- Venkatakrishnan limiter + slot-wise reconstruction increments ----
        if self.second_order:
            Q6, g6 = Q[:, :6], grad[:, :6, :]
            Qn = Qext[:, :6][self.nbr_ext]
            qmax = torch.maximum(Q6, Qn.amax(1))
            qmin = torch.minimum(Q6, Qn.amin(1))
            dq = torch.einsum("cmj,cvj->cmv", self.cell_dx, g6)  # [nc,M,6]
            eps2 = (self.K * (Qext[:, :6].amax(0) - Qext[:, :6].amin(0))) ** 2 + 1e-300
            dm = torch.where(dq > 0, (qmax - Q6)[:, None, :], (qmin - Q6)[:, None, :])
            num = (dm * dm + eps2) * dq + 2.0 * dq * dq * dm
            den = dq * (dm * dm + 2.0 * dq * dq + dm * dq + eps2)
            small = dq.abs() < 1e-30
            phi = torch.where(small, torch.ones_like(dq), num / torch.where(small, torch.ones_like(den), den))
            phi = phi.clamp(0.0, 1.0).amin(1)                    # [nc,6]
            dW = phi[:, None, :] * dq
            if self.turb_first_order:
                dW[..., 4:] = 0.0       # k, omega convected first-order (robust, standard)
            dW = dW.reshape(nc * M, 6)
        else:
            dW = torch.zeros(nc * M, 6, device=self.device, dtype=self.dtype)

        W6 = W
        def recon(cell, slot, fallback_cell):
            Wf = W6[cell] + dW[cell * M + slot]
            bad = (Wf[:, 0] <= 0) | (Wf[:, 3] <= 0) | (Wf[:, 4] < 0) | (Wf[:, 5] <= 0)
            return torch.where(bad[:, None], W6[fallback_cell], Wf)

        oi, ni = self.owner[:nfi], self.nbr[:nfi]
        WL = recon(oi, self.oslot[:nfi], oi)
        WR = recon(ni, self.nslot[:nfi], ni)
        Fi = self.riemann(WL, WR, self.n[:nfi], gam)

        WLb = recon(self.b_owner, self.oslot[nfi:], self.b_owner)
        Wb = self._bc_states(WLb, t)
        Fb = self._boundary_flux(WLb, Wb)
        Finv = torch.cat([Fi, Fb], 0)

        # ---- viscous flux over all faces ----
        Ftot = Finv
        if self.viscous:
            Ftot = Finv - self._viscous_flux(Q, Qext, Wb, grad, mu, mut, F1)

        Fbuf = torch.zeros(nf + 1, 6, device=self.device, dtype=self.dtype)
        Fbuf[:nf] = Ftot * self.S[:, None]
        net = (Fbuf[self.cf] * self.csign[..., None]).sum(1)
        out = -net / self.vol[:, None] + src
        if not self.viscous or not self.turb:
            out[:, 4:] = 0.0
        self.aux = dict(W=W, T=T, mu=mu, mut=mut, F1=F1, grad=grad, Fbuf=Fbuf, Wb=Wb)
        return out

    def _viscous_flux(self, Q, Qext, Wb, grad, mu, mut, F1):
        g = self.gas
        Tb = Wb[:, 3] / (Wb[:, 0] * g.R)
        Qb = torch.cat([Wb, Tb[:, None]], 1)
        QLf = Q[self.owner]
        QRf = torch.cat([Q, Qb], 0)[self.qR_idx]
        gavg = 0.5 * (grad[self.owner] + grad[self.gR_idx])
        e = self.fe
        corr = (QRf - QLf) / self.fdist[:, None] - (gavg * e[:, None, :]).sum(-1)
        gf = gavg + corr[..., None] * e[:, None, :]              # [nf,7,2]
        Qf = QLf + self.fw[:, None] * (QRf - QLf)
        rho, u, v, k, Tf = Qf[:, 0], Qf[:, 1], Qf[:, 2], Qf[:, 4].clamp(min=0.0), Qf[:, 6]
        muf = g.mu(Tf)
        if self.turb:
            mut_b = torch.where(self.b_is_wall, torch.zeros_like(mut[self.b_owner]), mut[self.b_owner])
            mutf = (torch.cat([mut, mut_b])[self.qR_idx] - mut[self.owner]) * self.fw + mut[self.owner]
            F1f = (torch.cat([F1, F1[self.b_owner]])[self.qR_idx] - F1[self.owner]) * self.fw + F1[self.owner]
            sk, sw = tb.blend_sigmas(F1f)
        else:
            mutf = torch.zeros_like(muf)
            sk = sw = torch.zeros_like(muf)
        me = muf + mutf
        nx, ny = self.n[:, 0], self.n[:, 1]
        dudx, dudy = gf[:, 1, 0], gf[:, 1, 1]
        dvdx, dvdy = gf[:, 2, 0], gf[:, 2, 1]
        div = dudx + dvdy
        rk = (2.0 / 3.0) * rho * k
        txx = me * (2.0 * dudx - (2.0 / 3.0) * div) - rk
        tyy = me * (2.0 * dvdy - (2.0 / 3.0) * div) - rk
        txy = me * (dudy + dvdx)
        tnx, tny = txx * nx + txy * ny, txy * nx + tyy * ny
        kap = g.cp * (muf / g.Pr + mutf / g.Pr_t)
        dTdn = gf[:, 6, 0] * nx + gf[:, 6, 1] * ny
        dkdn = gf[:, 4, 0] * nx + gf[:, 4, 1] * ny
        dwdn = gf[:, 5, 0] * nx + gf[:, 5, 1] * ny
        Fv = torch.stack([torch.zeros_like(tnx), tnx, tny,
                          u * tnx + v * tny + kap * dTdn + (muf + sk * mutf) * dkdn,
                          (muf + sk * mutf) * dkdn, (muf + sw * mutf) * dwdn], -1)
        if not self.turb:
            Fv[:, 3] = u * tnx + v * tny + kap * dTdn
            Fv[:, 4:] = 0.0
        return Fv

    # ------------------------------------------------------------------
    # helpers used by the time integrators
    # ------------------------------------------------------------------
    def gather_cells(self, face_vals_padded: torch.Tensor) -> torch.Tensor:
        """sum over each cell's faces of a [nf+1,...] face quantity (pad row must be 0)."""
        return face_vals_padded[self.cf].sum(1)

    @torch.no_grad()
    def spectral_data(self, U):
        """Per-face convective spectral radius lam_f, viscous diffusivity coefficient and
        per-cell Lambda_c = 0.5 * sum_f S_f lam_f. Call after rhs(U) (re-uses aux)."""
        g = self.gas
        W = self.aux["W"] if "W" in self.aux else g.cons_to_prim(U)
        a = torch.sqrt(g.gamma * W[:, 3] / W[:, 0])
        un_c = (W[:, 1:3][self.owner] * self.n).sum(-1)
        un_n = (W[:, 1:3][self.gR_idx] * self.n).sum(-1)
        lam = 0.5 * (un_c.abs() + a[self.owner] + un_n.abs() + a[self.gR_idx])
        # NOTE: on a periodic/interior face the neighbour uses the same normal, so this is symmetric.
        lam_pad = torch.zeros(self.nf + 1, device=self.device, dtype=self.dtype)
        lam_pad[:self.nf] = lam
        Lam = 0.5 * self.gather_cells(lam_pad * torch.cat([self.S, self.S.new_zeros(1)]))
        Dv = torch.zeros_like(lam_pad)
        if self.viscous:
            mu, mut, rho = self.aux["mu"], self.aux["mut"], W[:, 0]
            nu = torch.maximum(4.0 / 3.0 * (mu + mut),
                               g.gamma * (mu / g.Pr + mut / g.Pr_t)) / rho
            nuf = 0.5 * (nu[self.owner] + nu[self.gR_idx])
            Dv[:self.nf] = nuf * self.S / self.fdist
        return dict(lam=lam_pad, Lam=Lam, Dv=Dv)

    @torch.no_grad()
    def boundary_jacobian(self, U, t=0.0):
        """Finite-difference 6x6 Jacobian d(S*Fb)/dU_cell of every boundary-face flux
        (first-order, cell-centred state). Returns [nbf,6,6]. Cheap: boundary faces only."""
        g = self.gas
        Ub = U[self.b_owner]

        def flux(Uc):
            W = g.cons_to_prim(Uc)
            Wb = self._bc_states(W, t)
            return self._boundary_flux(W, Wb) * self.S[self.nfi:, None]

        F0 = flux(Ub)
        a = torch.sqrt(g.gamma * g.p_floor + 0 * Ub[:, 0]).clamp(min=1.0)
        W0 = g.cons_to_prim(Ub)
        scale = torch.stack([W0[:, 0], W0[:, 0] * (self.aux["W"][self.b_owner][:, 1:3].norm(dim=1) + 1.0 + torch.sqrt(g.gamma * W0[:, 3] / W0[:, 0])),
                             W0[:, 0] * (self.aux["W"][self.b_owner][:, 1:3].norm(dim=1) + 1.0 + torch.sqrt(g.gamma * W0[:, 3] / W0[:, 0])),
                             W0[:, 3] * 2.5, Ub[:, 0] * 1e-6 + 1e-12, Ub[:, 0] * 1e-6 + 1e-12], 1)
        J = torch.zeros(Ub.shape[0], 6, 6, device=U.device, dtype=U.dtype)
        for j in range(6):
            eps = 1e-6 * scale[:, j]
            Up = Ub.clone()
            Up[:, j] += eps
            J[:, :, j] = (flux(Up) - F0) / eps[:, None]
        return J
