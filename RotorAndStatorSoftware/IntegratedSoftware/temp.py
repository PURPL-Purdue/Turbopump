"""
Centrifugal impeller prototype design

Meridional flow is solved with a streamline-curvature (SLC) method:
radial equilibrium is enforced along quasi-orthogonals (constant-t stations),
streamlines are relaxed until every one carries the same mass fraction.
"""
from __future__ import annotations

import math
import os
import warnings
from dataclasses import dataclass
from typing import Callable, Optional
import numpy as np
import cadquery as cq

_trapz = getattr(np, "trapezoid", None) or np.trapz


@dataclass
class ImpellerParams:
    # operating point
    rpm: float
    flow_rate: float # [m^3/s] delivered flow
    desired_head: float # [m]
    rho: float = 998.0
    g: float = 9.80665

    # efficiencies
    n_h: float = 0.85 # hydraulic
    n_v: float = 0.95 # volumetric (impeller flow = Q / n_v)
    n_m: float = 0.95 # mechanical
    n_p: Optional[float] = None # overall; default n_h*n_v*n_m

    # inlet
    v1: Optional[float] = None
    v1_m: Optional[float] = None # if given -> hub diameter sized from continuity
    v1_t: float = 0.0 # swirl at mean radius (from inducer)
    inlet_swirl_model: str = "free_vortex" # free_vortex|constant|solid_body|power|constant_alpha
    inlet_swirl_exp: float = 0.0 # exponent n for power model vu ~ r^n
    # only shapes the inlet profile that labels streamlines with (Gamma, rothalpy);
    # the SLC solves the real radial equilibrium at the LE itself.
    inlet_vm_equilibrium: bool = False
    incidence_deg: float = 0.0
    blockage: float = 0.90
    v2m_ratio: float = 0.9 # v_m2 / v_m1

    # slip
    slip_factor: Optional[float] = None # direct override
    slip_model: str = "gulich" # "gulich" or "wiesner" - i get correlation from CFturbio doc 

    # vel triangles (degrees & m/s)
    alpha1: Optional[float] = None
    beta1: Optional[float] = None
    w1: Optional[float] = None
    w1_m: Optional[float] = None
    w1_t: Optional[float] = None
    v1_components: Optional[tuple] = None # (v_t, v_ax, v_r)
    v2: Optional[float] = None
    v2_m: Optional[float] = None
    v2_u: Optional[float] = None
    alpha2: Optional[float] = None
    beta2: Optional[float] = None # relative flow angle at outlet
    w2: Optional[float] = None
    w2_m: Optional[float] = None
    w2_t: Optional[float] = None
    v2_components: Optional[tuple] = None

    # geometry [mm] cadquery uses mm
    d1: float = 100.0
    d2: float = 200.0
    d1_hub: Optional[float] = None
    axial_length: Optional[float] = None
    blade_thickness: float = 2.0
    n_blades: int = 8
    # (a, b): P1 = P0 + a*(axial span), P2 = P3 - b*(radial span). 0..1
    hub_handles: tuple = (0.5, 0.5)
    shroud_handles: tuple = (0.5, 0.5)

    shrouded: bool = True
    shroud_thickness: float = 3.0
    hub_thickness: float = 6.0
    bore_diameter: float = 20.0
    inlet_lip: float = 0.0 # axial extension of shroud upstream of its own LE point
    tip_clearance: float = 0.5 # unshrouded only

    # leading edge in the meridional plane (z positive downstream, hub LE at z = 0).
    # The LE is a cubic Bezier from the hub LE point (z=0, r=r1h) to the shroud LE
    # point (z=-le_shroud_offset, r=r1s). Defaults give a straight LE.
    le_shroud_offset: float = 0.0 # [mm] shroud LE sits this far UPSTREAM of the hub LE
    # inner control points as (along-chord fraction, normal offset / chord length);
    # a positive normal offset pushes that part of the LE downstream (swept back),
    # negative pushes it upstream (swept forward).
    le_p1: tuple = (1 / 3, 0.0) # near the hub end
    le_p2: tuple = (2 / 3, 0.0) # near the shroud end
    le_blend: float = 0.3 # LE shape fades into the plain hub/shroud blend over this fraction of t

    # loading
    # loading_fn(xi) = SHAPE of d(r*vu)/dxi along normalized meridional length
    # (normalized internally, so only the shape matters).
    loading_fn: Optional[Callable[[float], float]] = None
    loading_type: str = "linear" # linear|front|aft|double_linear (if no loading_fn)
    loading_peak: float = 0.5 # peak location for double_linear

    # splitters
    splitters: bool = True
    splitter_start: float = 0.35 # LE as fraction of mid-streamline meridional length
    num_splitters_per_blade: int = 1
    splitter_pitch_offset: Optional[float] = None  # fraction of pitch between successive splitters, None = equally spaced

    # meridional streamline-curvature solver
    n_slc_per_span: int = 4 # SLC streamlines per spanwise interval (design sections are every n-th line)
    slc_iter: int = 40
    slc_relax: float = 0.5
    slc_tol: float = 1e-4 # max change in streamline position (fraction of station length)
    slc_smooth: int = 25 # moving-average window [points of n_fine] for streamline position / angle / curvature (curvature is a 2nd derivative: too small a window makes the iteration diverge)
    # include the spanwise gradient of the blade-loading increment (d Gamma / dq) in the equilibrium.
    # Off: loading is taken as uniform along quasi-normals (only inlet-swirl, rothalpy and
    # curvature drive the v_m profile). On is physically more complete but very stiff for
    # slanted LEs / high-rpm small impellers.
    slc_loading_gradient: bool = False

    # other
    rotation: str = "ccw"
    stacking: str = "te" # "te": TE radial line; "le": LE radial line
    n_span: int = 5
    n_chord: int = 36
    n_fine: int = 400
    trim_eps: float = 0.0 # fraction of t trimmed off the TE
    root_penetration: float = 0.5 # mm, into hub (and shroud if shrouded)
    perform_union: bool = True


"""
helpers
"""
def _bez(P, t):
    t = np.asarray(t, float)[:, None]
    return ((1 - t) ** 3) * P[0] + 3 * ((1 - t) ** 2) * t * P[1] \
        + 3 * (1 - t) * t ** 2 * P[2] + t ** 3 * P[3]


def _dbez(P, t):
    t = np.asarray(t, float)[:, None]
    return 3 * ((1 - t) ** 2 * (P[1] - P[0]) + 2 * (1 - t) * t * (P[2] - P[1])
                + t ** 2 * (P[3] - P[2]))


def _cumtrapz(y, x):
    out = np.zeros(len(y))
    out[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))
    return out


def _massavg(r, f, w=None):
    w = np.ones_like(r) if w is None else w
    return _trapz(f * w * r, r) / _trapz(w * r, r)


def _smooth(a, n):
    """Moving average along the last axis (edge-padded, so constant rows are untouched)."""
    n = int(n)
    if n <= 1:
        return a
    n += (n % 2 == 0)
    h = n // 2
    k = np.ones(n) / n
    pad = np.pad(a, [(0, 0)] * (a.ndim - 1) + [(h, h)], mode="edge")
    return np.apply_along_axis(lambda v: np.convolve(v, k, mode="valid"), -1, pad)


class Impeller:
    SWIRL_EXPONENTS = {"free_vortex": -1.0, "constant": 0.0, "solid_body": 1.0}

    def __init__(self, params: ImpellerParams):
        self.p = params
        self.omega = 2 * math.pi * params.rpm / 60.0
        self.dir = 1 if params.rotation.lower() == "ccw" else -1

    def solve(self):
        """
        solve ze impeller
        """
        self._size_inlet()
        self._euler_outlet()
        self._meridional()
        self._slc()
        self._streamlines()
        self._fill_triangles()
        return self

    # inlet sizing + inlet profile
    def _size_inlet(self):
        p = self.p
        self.Qi = p.flow_rate / p.n_v # flow through impeller
        d1h_min = p.bore_diameter
        if p.v1_m is not None: # continuity -> hub dia
            A = self.Qi / (p.v1_m * p.blockage) * 1e6 # mm^2
            d1h = math.sqrt(max(p.d1 ** 2 - 4 * A / math.pi, 0.0))
            d1h = max(d1h, d1h_min)
        elif p.d1_hub is not None:
            d1h = p.d1_hub
        else:
            d1h = max(0.35 * p.d1, d1h_min)
        if d1h >= p.d1:
            raise ValueError("Hub diameter >= eye diameter; increase d1 or lower v1_m.")
        self.d1h = d1h
        self.r1h, self.r1s = d1h / 2, p.d1 / 2
        self.rm = math.sqrt(0.5 * (self.r1h ** 2 + self.r1s ** 2)) # area-weighted
        A1 = math.pi / 4 * (p.d1 ** 2 - d1h ** 2) * 1e-6 * p.blockage
        self.v1_m = self.Qi / A1
        p.v1_m = self.v1_m

        # inlet profile on a dense radial grid (used for Euler + to label streamlines)
        self.r_in, self.vu_in, self.vm_in = self._inlet_profile()
        w = self.vm_in
        self.Gamma1_mean = _massavg(self.r_in, self.r_in * 1e-3 * self.vu_in, w)  # m^2/s

        # mass fraction vs radius -> Gamma(psi): each SLC streamline keeps the Gamma and
        # rothalpy of the fluid it started with
        psi = _cumtrapz(self.vm_in * self.r_in, self.r_in)
        self.psi_in = psi / psi[-1]
        self.gam_in = self.r_in * 1e-3 * self.vu_in

    def _inlet_profile(self):
        """
        Inlet swirl / meridional velocity vs radius (straight annulus, eye plane).

        vu models (vu = v1_t * (r/rm)^n, vm uniform unless noted):
          free_vortex   n = -1   (r*vu = const; zero vorticity -> vm stays uniform)
          constant      n =  0   (uniform swirl)
          solid_body    n = +1   (forced vortex, vu = omega_s * r)
          power         n = inlet_swirl_exp (e.g. -0.5 for a 'half' vortex)
          constant_alpha         vu/vm = tan(alpha) = const. Analytical SRVE solution:
                                 vm ~ r^(-sin^2 alpha), vu = tan(alpha)*vm

        Simple radial equilibrium (negligible streamline curvature, const. h0):
              vm dvm/dr + (vu/r) d(r vu)/dr = 0
        enabled for the vu models with inlet_vm_equilibrium=True:
              vm^2(r) = C - 2 * int (vu/r) d(r vu)/dr dr
        and C chosen so the mass-averaged vm equals v1_m. Free vortex gives
        d(r vu)/dr = 0 -> vm uniform, as expected.

        NOTE: this is only the eye-plane profile. Within the impeller the SLC solves
        the full equilibrium (curvature + blade loading + rothalpy) at every station.
        """
        p = self.p
        r = np.linspace(self.r1h, self.r1s, 201)
        model = p.inlet_swirl_model
        if model == "constant_alpha":
            k = p.v1_t / self.v1_m
            s2 = k * k / (1 + k * k)
            vm = (r / self.rm) ** (-s2)
            vu = k * vm
            sc = self.v1_m / _massavg(r, vm)
            return r, vu * sc, vm * sc
        if model == "power":
            n = p.inlet_swirl_exp
        elif model in self.SWIRL_EXPONENTS:
            n = self.SWIRL_EXPONENTS[model]
        else:
            raise ValueError(f"unknown inlet_swirl_model '{model}'")
        vu = p.v1_t * (r / self.rm) ** n
        vm = np.full_like(r, self.v1_m)
        if p.inlet_vm_equilibrium:
            Gam = r * vu * 1e-3                             # m^2/s
            integrand = vu / (r * 1e-3) * np.gradient(Gam, r * 1e-3)
            I = _cumtrapz(integrand, r * 1e-3)
            vm = np.sqrt(np.maximum(self.v1_m ** 2 - 2 * I, 1e-6))
            vm *= self.v1_m / _massavg(r, vm)
        return r, vu, vm

    # euler turbomachinery, weisner/gulich slip, outlet triangle
    def _slip(self, beta2b):
        p = self.p
        if p.slip_factor is not None:
            return p.slip_factor
        z = p.n_blades
        wz = 1 - math.sqrt(math.sin(beta2b)) / z ** 0.7
        if p.slip_model == "wiesner":
            return wz
        nq = self.nq
        f1 = max(0.98, 1.02 + 1.2e-3 * (nq - 50))
        eta_lim = math.exp(-8.16 * math.sin(beta2b) / z)
        out = []
        for d in (self.d1h, p.d1): # hub, shroud
            ratio = d / p.d2
            kw = 1.0 if ratio <= eta_lim else 1 - ((ratio - eta_lim) / (1 - eta_lim)) ** 3
            out.append(f1 * wz * kw)
        return 0.5 * (out[0] + out[1])

    def _euler_outlet(self):
        p, w = self.p, self.omega
        self.nq = p.rpm * math.sqrt(p.flow_rate) / p.desired_head ** 0.75
        r2 = p.d2 / 2000.0
        u2 = w * r2
        E = p.g * p.desired_head / p.n_h # specific Euler work
        vu2 = (E + w * self.Gamma1_mean) / u2
        vm2 = p.v2m_ratio * self.v1_m
        # outlet width from continuity: Qi = 2 pi r2 b2 vm2 * blockage
        self.b2 = self.Qi / (2 * math.pi * r2 * vm2 * p.blockage) * 1e3 # mm

        beta = math.radians(30.0)
        for _ in range(100):
            gam = self._slip(beta)
            den = gam * u2 - vu2
            if den <= 0:
                raise ValueError("Slip-corrected u2 <= vu2: head too high for this "
                                 "d2/rpm/blade count. Increase d2 or rpm."
                                 f" (d2={p.d2}, rpm={p.rpm}, n_blades={p.n_blades})"
                                 f" (u2={u2}, vu2={vu2}, gamma={gam})"
                                 f" (den={den})")
            new = math.atan2(vm2, den)
            if abs(new - beta) < 1e-9:
                beta = new
                break
            beta = 0.5 * beta + 0.5 * new
        self.slip = self._slip(beta)
        self.beta2_blade = beta
        self.vu2_inf = vu2 + (1 - self.slip) * u2
        self.u2, self.vu2, self.vm2 = u2, vu2, vm2

        # fill dataclass outputs (eye-plane mean-radius inlet triangle; the SLC-based
        # triangles at the actual LE are in self.tri)
        rm = self.rm
        vu1 = float(np.interp(rm, self.r_in, self.vu_in))
        vm1 = float(np.interp(rm, self.r_in, self.vm_in))
        u1 = w * rm * 1e-3
        p.v1_m = vm1
        p.v1_t = vu1
        p.v1 = math.hypot(vm1, vu1)
        p.alpha1 = math.degrees(math.atan2(vm1, vu1))
        p.w1_t, p.w1_m = u1 - vu1, vm1
        p.w1 = math.hypot(p.w1_t, vm1)
        p.beta1 = math.degrees(math.atan2(vm1, p.w1_t)) + p.incidence_deg
        p.v1_components = (vu1, vm1, 0.0)
        p.v2_u, p.v2_m = vu2, vm2
        p.v2 = math.hypot(vu2, vm2)
        p.alpha2 = math.degrees(math.atan2(vm2, vu2))
        p.w2_t, p.w2_m = u2 - vu2, vm2
        p.w2 = math.hypot(p.w2_t, vm2)
        p.beta2 = math.degrees(math.atan2(vm2, p.w2_t))
        p.v2_components = (vu2, 0.0, vm2)
        if p.n_p is None:
            p.n_p = p.n_h * p.n_v * p.n_m
        self.shaft_power = p.rho * p.g * p.flow_rate * p.desired_head / p.n_p   # W

    # meridional geometry: hub / shroud / LE Beziers and the station (quasi-orthogonal) map
    def _meridional(self):
        p = self.p
        r1h, r1s, r2, b2 = self.r1h, self.r1s, p.d2 / 2, self.b2
        L = p.axial_length or max(0.30 * p.d2, 1.6 * b2)
        if L <= b2:
            raise ValueError("axial_length must exceed the outlet width b2.")
        self.L = L
        ha, hb = p.hub_handles
        sa, sb = p.shroud_handles
        zs = L - b2
        z_s0 = -p.le_shroud_offset # shroud LE (upstream of the hub LE when offset > 0)
        if zs - z_s0 <= 0:
            raise ValueError("le_shroud_offset too large for this axial_length / b2.")
        # control points as (z, r)
        self.Ph = np.array([[0, r1h], [ha * L, r1h], [L, r2 - hb * (r2 - r1h)], [L, r2]], float)
        self.Ps = np.array([[z_s0, r1s], [z_s0 + sa * (zs - z_s0), r1s],
                            [zs, r2 - sb * (r2 - r1s)], [zs, r2]], float)

        # leading-edge Bezier: hub LE point -> shroud LE point
        P0, P3 = self.Ph[0], self.Ps[0]
        d = P3 - P0
        dl = float(np.hypot(*d))
        nh = np.array([d[1], -d[0]]) / dl # chord rotated -90 deg: points downstream for a radial-ish chord
        if nh[0] < 0:
            nh = -nh
        P1 = P0 + p.le_p1[0] * d + p.le_p1[1] * dl * nh
        P2 = P0 + p.le_p2[0] * d + p.le_p2[1] * dl * nh
        self.Ple = np.array([P0, P1, P2, P3], float)

        self.t = np.linspace(0, 1, p.n_fine)
        self.t_end = 1.0 - p.trim_eps
        self.H = _bez(self.Ph, self.t)
        self.S = _bez(self.Ps, self.t)
        # LE shape correction fades out downstream (smootherstep -> C2 continuous)
        x = np.clip(self.t / max(p.le_blend, 1e-6), 0.0, 1.0)
        self.le_fade = 1.0 - x ** 3 * (x * (6 * x - 15) + 10)

        # unit normals of hub / shroud contours pointing INTO the passage (for root offsets)
        def _normal(P, toward):
            T = _dbez(P, self.t)
            n = np.column_stack([-T[:, 1], T[:, 0]])
            n /= np.maximum(np.hypot(n[:, 0], n[:, 1]), 1e-12)[:, None]
            sgn = np.sign(np.sum(n * toward, axis=1))
            return n * np.where(sgn == 0, 1.0, sgn)[:, None]
        self.nrm_h = _normal(self.Ph, self.S - self.H)
        self.nrm_s = _normal(self.Ps, self.H - self.S)

    def _X_of(self, sig, tix=None):
        """
        (z, r) [mm] of the points at blend parameter sig (n, nt) on the constant-t stations.
        Plain blend (1-s)H(t) + s S(t), plus the LE Bezier correction faded out with t.
        """
        sl = slice(None) if tix is None else slice(tix, tix + 1)
        H, S = self.H[sl][None], self.S[sl][None]
        fade = self.le_fade[sl][None, :, None]
        sg = sig[:, :, None]
        chord = (1 - sg) * self.Ph[0] + sg * self.Ps[0]
        le = _bez(self.Ple, sig.ravel()).reshape(sig.shape + (2,))
        return (1 - sg) * H + sg * S + fade * (le - chord)

    # streamline-curvature solver
    def _line_geometry(self, sig):
        """Geometry of the current streamlines and stations, SI units (m, rad)."""
        X = self._X_of(sig) * 1e-3
        Z, R = X[..., 0], X[..., 1]
        nL = len(Z)
        sm = self.p.slc_smooth
        seg = np.hypot(np.diff(Z, axis=1), np.diff(R, axis=1))
        m = np.concatenate([np.zeros((nL, 1)), np.cumsum(seg, axis=1)], axis=1)
        phi = np.unwrap(np.arctan2(np.gradient(R, axis=1), np.gradient(Z, axis=1)), axis=1)
        phi = _smooth(phi, sm) # angle of the meridional streamline from the z axis
        kappa = _smooth(np.array([np.gradient(phi[k], m[k]) for k in range(nL)]), sm) # d phi / d m
        ec = np.gradient(X, axis=0) # station direction (hub -> shroud)
        ec /= np.maximum(np.hypot(ec[..., 0], ec[..., 1]), 1e-12)[..., None]
        sin_e = ec[..., 0] * np.cos(phi) + ec[..., 1] * np.sin(phi) # component along the streamline
        cos_e = -ec[..., 0] * np.sin(phi) + ec[..., 1] * np.cos(phi) # component normal to it
        dc = np.hypot(np.diff(Z, axis=0), np.diff(R, axis=0)) # (nL-1, nt)
        return dict(X=X, Z=Z, R=R, m=m, phi=phi, kappa=kappa, sin_e=sin_e, cos_e=cos_e, dc=dc)

    def _solve_stations(self, geo, Gf, Geq, dGdm, Ik, dydm):
        """
        Radial equilibrium along every station (quasi-orthogonal), y = v_m^2 / 2.

        Rothalpy I = p/rho + (v_m^2 + v_u^2)/2 - omega*Gamma is constant along a streamline,
        and the momentum balance normal to the streamline (centripetal acceleration from
        curvature + swirl, blade-force normal component neglected) gives, with e the angle
        between the station and the streamline normal:

          v_m dv_m/dq = dI/dq + kappa v_m^2 - (w_u/r) dGamma/dq
          dy/dc = 2 kappa cos(e) y + dI/dc - (w_u/r) (dGamma/dc - sin(e) dGamma/dm) + sin(e) dy/dm

        which is linear in y along the station c (integrated analytically per interval).
        The free constant (y at the hub) is fixed by continuity with a bisection.
        """
        nL, nt = geo["R"].shape
        R, dc = geo["R"], geo["dc"]
        cose = np.clip(geo["cos_e"], 0.05, None)
        sine = geo["sin_e"]
        g = 2 * np.pi * R * cose * self.p.blockage

        def flow(v):
            return 0.5 * np.sum((g[:-1] * v[:-1] + g[1:] * v[1:]) * dc, axis=0)

        A = flow(np.ones((nL, nt)))
        vbar = self.Qi / A
        avg = lambda a: 0.5 * (a[:-1] + a[1:])
        ce, se = avg(cose), avg(sine)
        wur = avg(Gf / R ** 2 - self.omega) # w_u / r (full flow Gamma)
        dGdc = np.diff(Geq, axis=0) / dc # spanwise gradient of the Gamma that drives equilibrium
        dIdc = np.diff(Ik)[:, None] / dc
        a = 2 * avg(geo["kappa"]) * ce
        b = dIdc - wur * (dGdc - se * avg(dGdm)) + se * avg(dydm)
        x = a * dc
        E = np.exp(x)
        phi1 = np.where(np.abs(x) < 1e-8, 1 + 0.5 * x, np.expm1(x) / np.where(x == 0, 1.0, x))
        F = b * dc * phi1
        P = np.ones((nL, nt))
        G = np.zeros((nL, nt))
        for k in range(nL - 1):
            P[k + 1] = E[k] * P[k]
            G[k + 1] = E[k] * G[k] + F[k]

        ymin = 0.5 * (0.05 * vbar) ** 2 # floor: hub/shroud "separation" instead of NaN
        Gmax, Pmin = np.abs(G).max(0), P.min(0)
        lo = -Gmax / Pmin - 1.0
        hi = (Gmax + 32 * vbar ** 2) / Pmin
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            q = flow(np.sqrt(2 * np.maximum(P * mid + G, ymin)))
            big = q > self.Qi
            hi = np.where(big, mid, hi)
            lo = np.where(big, lo, mid)
        y0 = 0.5 * (lo + hi)
        yraw = P * y0 + G
        y = np.maximum(yraw, ymin)
        v = np.sqrt(2 * y)
        inc = 0.5 * (g[:-1] * v[:-1] + g[1:] * v[1:]) * dc / self.Qi
        psi = np.concatenate([np.zeros((1, nt)), np.cumsum(inc, axis=0)], axis=0)
        psi /= psi[-1]
        return v, y, psi, A, int(np.sum(yraw < ymin))

    def _slc(self):
        p = self.p
        nsp = max(p.n_span, 2)
        step = max(int(p.n_slc_per_span), 1)
        nL = (nsp - 1) * step + 1
        nt = len(self.t)
        om = self.omega
        r2 = p.d2 / 2000.0
        self.nL, self.step = nL, step
        self.psi_t = np.linspace(0, 1, nL) # mass-fraction label of each streamline
        self.Gam1 = np.interp(self.psi_t, self.psi_in, self.gam_in)
        self.Ik = -om * self.Gam1 # rothalpy, gauge: inlet total pressure = 0
        # Gamma = r*vu along the blade: flow (with slip) and blade-metal (no slip)
        Gam2f, Gam2b = r2 * self.vu2, r2 * self.vu2_inf
        xi_tab = np.linspace(0, 1, 501)
        sh = self.loading_shape(xi_tab)
        C_tab = _cumtrapz(sh, xi_tab)
        C_tab /= C_tab[-1]

        sig = np.tile(self.psi_t[:, None], (1, nt))
        y = None
        self.slc_hist = []
        for it in range(p.slc_iter + 1):
            geo = self._line_geometry(sig)
            m = geo["m"]
            # loading is prescribed per station (same xi across the span at a quasi-orthogonal),
            # so the spanwise Gamma gradient comes only from the inlet swirl, not from arc-length mismatch
            xi_st = (m[nL // 2] / m[nL // 2, -1])[None, :]
            Cx = np.broadcast_to(np.interp(xi_st, xi_tab, C_tab), (nL, nt))
            Gf = self.Gam1[:, None] + (Gam2f - self.Gam1[:, None]) * Cx
            # Gamma used for the spanwise gradient: inlet part only unless slc_loading_gradient
            Geq = Gf if p.slc_loading_gradient else np.broadcast_to(self.Gam1[:, None], (nL, nt))
            dGdm = np.array([np.gradient(Geq[k], m[k]) for k in range(nL)])
            if y is None:
                dydm = np.zeros((nL, nt))
            else:
                dydm = _smooth(np.array([np.gradient(y[k], m[k]) for k in range(nL)]), p.slc_smooth)
            v, y, psi, A, nclip = self._solve_stations(geo, Gf, Geq, dGdm, self.Ik, dydm)
            new = np.empty_like(sig)
            for j in range(nt): # move each line to where its mass fraction is
                new[:, j] = np.interp(self.psi_t, psi[:, j], sig[:, j])
            new = _smooth(new, p.slc_smooth) # damp station-to-station ripple (curvature amplifies it)
            err = float(np.max(np.abs(new - sig)))
            self.slc_hist.append(err)
            if err < p.slc_tol or it == p.slc_iter:
                break
            sig = sig + p.slc_relax * (new - sig)
        self.slc_converged = err < p.slc_tol
        if not self.slc_converged:
            warnings.warn(f"SLC not converged after {p.slc_iter} iterations (residual {err:.2e}); "
                          "raise slc_iter or lower slc_relax.")
        if nclip:
            warnings.warn(f"SLC: v_m was floored at {nclip} grid points (flow wants to separate "
                          "there). Check loading / meridional contour / inlet swirl.")
        self.sig, self.geo = sig, geo
        self.Xmm = geo["X"] * 1e3
        self.vm_f, self.psi_f = v, psi
        self.Gf = Gf
        self.Gb = self.Gam1[:, None] + (Gam2b - self.Gam1[:, None]) * Cx
        self.area = A # flow area incl. blockage per station [m^2]
        self.area_geo = A / p.blockage
        cs = np.concatenate([np.zeros((1, nt)), np.cumsum(geo["dc"], axis=0)], axis=0)
        self.c_norm = cs / cs[-1]

    # loading -> velocity triangles -> blade angles per streamline
    def loading_shape(self, xi):
        p = self.p
        xi = np.asarray(xi, float)
        if p.loading_fn is not None:
            return np.array([p.loading_fn(float(x)) for x in xi])
        k = p.loading_type
        if k == "linear": # constant d(r vu)/dxi
            return np.ones_like(xi)
        if k == "front":
            return 1.6 - 1.2 * xi
        if k == "aft":
            return 0.4 + 1.2 * xi
        if k == "double_linear": # triangular, peak at loading_peak
            xp = min(max(p.loading_peak, 1e-3), 1 - 1e-3)
            return np.where(xi < xp, xi / xp, (1 - xi) / (1 - xp)) + 0.05
        raise ValueError(f"unknown loading_type '{k}'")

    def _streamlines(self):
        p = self.p
        nL = self.nL
        om = self.omega
        m_mm = self.geo["m"] * 1e3
        xi_all = self.geo["m"] / self.geo["m"][:, -1:]
        # splitter LE: station where the mid streamline reaches splitter_start
        self.t_s = float(np.interp(p.splitter_start, xi_all[nL // 2], self.t))
        Zl = p.n_blades
        Ns = p.num_splitters_per_blade if p.splitters else 0
        Zloc = Zl * (1 + Ns * (self.t >= self.t_s))
        self.s_span = np.linspace(0, 1, max(p.n_span, 2))

        lines = []
        for k in range(nL):
            z, r = self.Xmm[k, :, 0], self.Xmm[k, :, 1]
            m, xi = m_mm[k], xi_all[k]
            u = om * r * 1e-3
            vm = self.vm_f[k]
            vu, vub = self.Gf[k] / (r * 1e-3), self.Gb[k] / (r * 1e-3)
            wt, wtb = u - vu, u - vub
            w = np.hypot(vm, wt)
            beta_flow = np.arctan2(vm, wt)
            # blade angle follows the no-slip Gamma; flow angle includes slip
            beta = np.arctan2(vm, wtb) + math.radians(p.incidence_deg) * (1 - xi) # LE incidence fade
            beta = np.clip(beta, math.radians(2), math.radians(178))

            # blade-to-blade wrap: r dtheta = dm / tan(beta)
            dth = _cumtrapz(1.0 / (r * np.tan(beta)), m)
            theta = self.dir * (dth[-1] - dth) if p.stacking == "te" else -self.dir * dth

            # PS/SS relative velocities from loading: dp = rho w dw = 2pi/Z rho vm dGamma/dm
            dGdm = np.gradient(self.Gf[k], m * 1e-3)
            dw = (2 * math.pi / Zloc) * vm * dGdm / np.maximum(w, 1e-6)
            w_ps, w_ss = w - 0.5 * dw, w + 0.5 * dw
            # static pressure / rho from rothalpy: p/rho = I - w^2/2 + u^2/2 (gauge: p_t,in = 0)
            pr = lambda ww: self.Ik[k] + 0.5 * u ** 2 - 0.5 * ww ** 2
            lines.append(dict(z=z, r=r, m=m, xi=xi, vm=vm, vu=vu, vu_b=vub, wt=wt, u=u,
                              w=w, beta=beta, beta_flow=beta_flow, theta=theta, dw=dw,
                              w_ps=w_ps, w_ss=w_ss, Gamma=self.Gf[k],
                              prho=pr(w), prho_ps=pr(w_ps), prho_ss=pr(w_ss)))

        # pressure coefficient referenced to the static pressure and relative velocity at the
        # shroud LE point:  Cp = (p - p_ref) / (0.5 rho w_ref^2)
        ref = lines[-1]
        p_ref, den = ref["prho"][0], 0.5 * ref["w"][0] ** 2
        self.w_ref = ref["w"][0]
        for d in lines:
            for key in ("", "_ps", "_ss"):
                d["cp" + key] = (d["prho" + key] - p_ref) / den
        self.lines = lines
        self.str = [lines[i * self.step] for i in range(len(self.s_span))] # design sections

        for s, d in zip(self.s_span, self.str):
            if np.any(d["beta"] > math.radians(90)):
                warnings.warn(f"span {s:.2f}: beta_b > 90 deg (w_t < 0). Loading adds swirl too early "
                              "for the local u; use a more aft-loaded shape (loading_type='aft'/'linear').")

    # velocity triangles at LE / TE from the SLC solution
    def _fill_triangles(self):
        p = self.p
        self.tri = {"in": [], "out": []}
        for name, k in (("hub", 0), ("mid", self.nL // 2), ("shroud", self.nL - 1)):
            d = self.lines[k]
            for loc, j in (("in", 0), ("out", -1)):
                u, vm, vu, vub = d["u"][j], d["vm"][j], d["vu"][j], d["vu_b"][j]
                wt, wtb = u - vu, u - vub
                inc = p.incidence_deg if loc == "in" else 0.0
                self.tri[loc].append(dict(
                    name=name, r=d["r"][j], u=u, vm=vm, vu=vu, vu_b=vub,
                    v=math.hypot(vm, vu), w=math.hypot(vm, wt), w_b=math.hypot(vm, wtb),
                    alpha=math.degrees(math.atan2(vm, vu)),
                    beta=math.degrees(math.atan2(vm, wt)),
                    beta_blade=math.degrees(math.atan2(vm, wtb)) + inc))

    def summary(self):
        p = self.p
        print(f"nq = {self.nq:.1f}   slip = {self.slip:.3f}   shaft power = {self.shaft_power/1e3:.2f} kW")
        print(f"d1 = {p.d1:.1f}  d1_hub = {self.d1h:.1f}  d2 = {p.d2:.1f}  b2 = {self.b2:.2f}  L = {self.L:.1f} mm")
        print(f"u2 = {self.u2:.1f}  vu2 = {self.vu2:.1f}  vm1(eye) = {self.v1_m:.2f}  vm2 = {self.vm2:.2f} m/s")
        print(f"beta1 (eye mean) = {p.beta1:.1f} deg   beta2 flow = {p.beta2:.1f} deg   beta2 blade = {math.degrees(self.beta2_blade):.1f} deg")
        print(f"LE: shroud {p.le_shroud_offset:.2f} mm upstream of hub, LE flow area = {self.area_geo[0]*1e6:.1f} mm^2, "
              f"TE flow area = {self.area_geo[-1]*1e6:.1f} mm^2 (no blockage)")
        print(f"SLC: {len(self.slc_hist)} iterations, residual {self.slc_hist[-1]:.1e}, "
              f"{'converged' if self.slc_converged else 'NOT converged'}")
        for nm, j in (("LE", 0), ("TE", -1)):
            print(f"  vm at {nm}: hub {self.lines[0]['vm'][j]:.2f}  mid {self.lines[self.nL//2]['vm'][j]:.2f}  "
                  f"shroud {self.lines[-1]['vm'][j]:.2f} m/s")
        k = int(np.argmin([d["cp_ss"].min() for d in self.lines]))
        j = int(np.argmin(self.lines[k]["cp_ss"]))
        print(f"  min Cp (suction side) = {self.lines[k]['cp_ss'][j]:.2f} at span {self.psi_t[k]:.2f}, xi = {self.lines[k]['xi'][j]:.2f}"
              f"   (Cp ref: shroud LE, w_ref = {self.w_ref:.1f} m/s)")
        for s, d in zip(self.s_span, self.str):
            print(f"  span {s:4.2f}: beta_LE = {math.degrees(d['beta'][0]):5.1f}  "
                  f"beta_TE = {math.degrees(d['beta'][-1]):5.1f}  "
                  f"wrap = {math.degrees(abs(d['theta'][0]-d['theta'][-1])):6.1f} deg")

    def splitter_offsets(self):
        """Angular offsets [rad] of the splitters inside one blade pitch."""
        p = self.p
        if not p.splitters or p.num_splitters_per_blade < 1:
            return []
        pitch = 2 * math.pi / p.n_blades
        n = p.num_splitters_per_blade
        step = (1.0 / (n + 1)) if p.splitter_pitch_offset is None else p.splitter_pitch_offset
        return [self.dir * j * step * pitch for j in range(1, n + 1)]

    # plots
    def plot(self, show=True, save=None):
        """Overview: meridional contours, loading, blade angle, w, plan view, mid-span velocities."""
        import matplotlib.pyplot as plt
        p = self.p
        fig, ax = plt.subplots(2, 3, figsize=(18, 10))
        ax = ax.ravel()
        cols = plt.cm.viridis(np.linspace(0, 1, len(self.str)))
        lab = lambda i: ("hub" if i == 0 else "shroud" if i == len(self.str) - 1 else f"s={self.s_span[i]:.2f}")

        # 1 meridional contours
        for d in self.lines:
            ax[0].plot(d["z"], d["r"], color="0.8", lw=0.5)
        for i, d in enumerate(self.str):
            ax[0].plot(d["z"], d["r"], color=cols[i], lw=2.5 if i in (0, len(self.str) - 1) else 1, label=lab(i))
        i_s = int(np.searchsorted(self.t, self.t_s))
        for d in self.str:
            ax[0].plot(d["z"][i_s], d["r"][i_s], "r.")
        le = _bez(self.Ple, np.linspace(0, 1, 60))
        ax[0].plot(le[:, 0], le[:, 1], "k-", lw=2, label="LE (Bezier)")
        ax[0].plot(self.Ple[:, 0], self.Ple[:, 1], "k:", marker="s", ms=3, lw=0.6)
        ax[0].plot(self.Ph[:, 0], self.Ph[:, 1], "k:", lw=0.6)
        ax[0].plot(self.Ps[:, 0], self.Ps[:, 1], "k:", lw=0.6)
        ax[0].set(title="Meridional contours (red dots = splitter LE)", xlabel="z [mm]", ylabel="r [mm]")
        ax[0].set_aspect("equal"); ax[0].legend(fontsize=8)

        # 2 loading
        xi_m = self.str[len(self.str) // 2]["xi"]
        for i, d in enumerate(self.str):
            ax[1].plot(d["xi"], d["dw"], color=cols[i], label=lab(i))
        ax[1].set(title="Blade loading  Δw = w_ss - w_ps", xlabel="ξ (meridional)", ylabel="Δw [m/s]")
        ax2 = ax[1].twinx()
        sh = self.loading_shape(xi_m)
        ax2.plot(xi_m, sh / _trapz(sh, xi_m), "k--", label="dΓ/dξ shape")
        ax2.set_ylabel("normalized d(r·vu)/dξ")
        ax[1].legend(fontsize=8, loc="upper left")

        # 3 blade angle
        for i, d in enumerate(self.str):
            ax[2].plot(d["xi"], np.degrees(d["beta"]), color=cols[i], label=lab(i))
        ax[2].set(title="Blade angle from tangential (meridional plane)", xlabel="ξ", ylabel="β_b [deg]")
        ax[2].legend(fontsize=8); ax[2].grid(alpha=.3)

        # 4 relative velocity
        for i, d in enumerate(self.str):
            ax[3].plot(d["xi"], d["w"], color=cols[i], label=lab(i))
            if i in (0, len(self.str) - 1):
                ax[3].plot(d["xi"], d["w_ps"], "--", color=cols[i], lw=.8)
                ax[3].plot(d["xi"], d["w_ss"], ":", color=cols[i], lw=.8)
        ax[3].set(title="Relative velocity (dashed = PS, dotted = SS)", xlabel="ξ", ylabel="w [m/s]")
        ax[3].legend(fontsize=8); ax[3].grid(alpha=.3)

        # 5 plan view of hub/shroud streamlines
        pitch = 2 * math.pi / p.n_blades
        offs = self.splitter_offsets()
        for i, c, ls in ((0, "tab:blue", "-"), (len(self.str) - 1, "tab:red", "-")):
            d = self.str[i]
            for k in range(p.n_blades):
                a = k * pitch
                ax[4].plot(d["r"] * np.cos(d["theta"] + a), d["r"] * np.sin(d["theta"] + a), color=c, ls=ls, lw=1.2)
                for o in offs:
                    msk = self.t >= self.t_s
                    ax[4].plot(d["r"][msk] * np.cos(d["theta"][msk] + a + o),
                               d["r"][msk] * np.sin(d["theta"][msk] + a + o), color=c, ls="--", lw=1.0)
        ang = np.linspace(0, 2 * np.pi, 200)
        for rr in (self.r1h, self.r1s, p.d2 / 2):
            ax[4].plot(rr * np.cos(ang), rr * np.sin(ang), "k:", lw=.6)
        ax[4].set_aspect("equal")
        ax[4].set(title="Plan view: hub (blue) / shroud (red); splitters dashed", xlabel="x [mm]", ylabel="y [mm]")

        # 6 mid-span velocities
        d = self.str[len(self.str) // 2]
        for key, lbl in (("vm", "v_m"), ("vu", "v_u"), ("wt", "w_t"), ("u", "u")):
            ax[5].plot(d["xi"], d[key], label=lbl)
        ax[5].set(title="Mid-span velocity components", xlabel="ξ", ylabel="[m/s]")
        ax[5].legend(fontsize=8); ax[5].grid(alpha=.3)

        fig.tight_layout()
        if save:
            fig.savefig(save, dpi=130)
        if show:
            plt.show()
        return fig

    def plot_flow(self, show=True, save=None):
        """SLC results: v_m field, v_m along streamlines, spanwise v_m, flow area, Cp along lines and Cp field."""
        import matplotlib.pyplot as plt
        nL, nt = self.nL, len(self.t)
        fig, ax = plt.subplots(2, 3, figsize=(18, 10))
        ax = ax.ravel()
        Z, R = self.Xmm[..., 0], self.Xmm[..., 1]
        VM = np.array([d["vm"] for d in self.lines])
        CP = np.array([d["cp"] for d in self.lines])
        cols = plt.cm.viridis(np.linspace(0, 1, nL))
        mid = nL // 2
        xi_mid = self.lines[mid]["xi"]
        vbar = self.Qi / self.area

        # 1 v_m field + streamlines
        cs = ax[0].contourf(Z, R, VM, 30, cmap="turbo")
        fig.colorbar(cs, ax=ax[0], label="v_m [m/s]", shrink=0.8)
        for k in range(0, nL, self.step):
            ax[0].plot(Z[k], R[k], "k", lw=0.6)
        le = _bez(self.Ple, np.linspace(0, 1, 60))
        ax[0].plot(le[:, 0], le[:, 1], "w-", lw=1.5)
        ax[0].set(title="Meridional velocity field (lines = equal-mass-flow streamlines)", xlabel="z [mm]", ylabel="r [mm]")
        ax[0].set_aspect("equal")

        # 2 v_m along streamlines
        for k, d in enumerate(self.lines):
            ax[1].plot(d["xi"], d["vm"], color=cols[k], lw=2.5 if k in (0, nL - 1) else 0.9,
                       label="hub" if k == 0 else "shroud" if k == nL - 1 else None)
        ax[1].plot(xi_mid, vbar, "k--", lw=1.2, label="Q / A (mean)")
        ax[1].set(title="v_m along streamlines", xlabel="ξ", ylabel="v_m [m/s]")
        ax[1].legend(fontsize=8); ax[1].grid(alpha=.3)

        # 3 spanwise v_m profiles at several stations
        for f in (0.0, 0.25, 0.5, 0.75, 1.0):
            j = int(round(f * (nt - 1)))
            ax[2].plot(self.c_norm[:, j], VM[:, j], label=f"ξ_mid = {xi_mid[j]:.2f}")
            ax[2].axhline(vbar[j], color="0.8", lw=0.5)
        ax[2].set(title="Spanwise v_m at stations (hub → shroud; thin = mean)", xlabel="station length fraction", ylabel="v_m [m/s]")
        ax[2].legend(fontsize=8); ax[2].grid(alpha=.3)

        # 4 area
        A_mm2 = self.area * 1e6
        ax[3].plot(xi_mid, self.area_geo * 1e6, "C0:", label="flow area (no blockage)")
        ax[3].plot(xi_mid, A_mm2, "C0-", label="flow area (blocked)")
        ax[3].axvline(xi_mid[int(np.searchsorted(self.t, self.t_s))], color="r", ls=":", lw=0.8)
        ax[3].set(title=f"Passage area  A_TE/A_LE = {A_mm2[-1]/A_mm2[0]:.2f}", xlabel="ξ (mid streamline)", ylabel="A [mm²]")
        ax[3].grid(alpha=.3)
        axr = ax[3].twinx()
        axr.plot(xi_mid, vbar, "C3--", label="Q / A")
        axr.set_ylabel("mean v_m [m/s]", color="C3")
        h1, l1 = ax[3].get_legend_handles_labels()
        h2, l2 = axr.get_legend_handles_labels()
        ax[3].legend(h1 + h2, l1 + l2, fontsize=8, loc="best")

        # 5 Cp
        for k, c in ((0, "tab:blue"), (mid, "tab:green"), (nL - 1, "tab:red")):
            d = self.lines[k]
            nm = "hub" if k == 0 else "shroud" if k == nL - 1 else "mid"
            ax[4].plot(d["xi"], d["cp"], color=c, label=nm)
            ax[4].plot(d["xi"], d["cp_ps"], "--", color=c, lw=0.9)
            ax[4].plot(d["xi"], d["cp_ss"], ":", color=c, lw=1.2)
        ax[4].axhline(0, color="k", lw=0.5)
        ax[4].set(title="Pressure coefficient (dashed = PS, dotted = SS)", xlabel="ξ",
                  ylabel="Cp = (p - p_LE,shroud) / (½ρ w_LE,shroud²)")
        ax[4].legend(fontsize=8); ax[4].grid(alpha=.3)

        # 6 Cp field
        cs = ax[5].contourf(Z, R, CP, 30, cmap="RdBu_r")
        fig.colorbar(cs, ax=ax[5], label="Cp (blade-mean)", shrink=0.8)
        ax[5].set(title="Mean static pressure coefficient", xlabel="z [mm]", ylabel="r [mm]")
        ax[5].set_aspect("equal")

        fig.tight_layout()
        if save:
            fig.savefig(save, dpi=130)
        if show:
            plt.show()
        return fig

    @staticmethod
    def _draw_triangle(ax, T, loc):
        from matplotlib.patches import Arc
        u, vm, vu = T["u"], T["vm"], T["vu"]
        O, U, P = np.array([0.0, 0.0]), np.array([u, 0.0]), np.array([vu, vm])

        def arrow(a, b, c, ls="-", lw=2.0):
            ax.annotate("", xy=b, xytext=a, arrowprops=dict(
                arrowstyle="-|>", color=c, lw=lw, linestyle=ls, shrinkA=0, shrinkB=0))

        arrow(O, U, "k")
        arrow(O, P, "tab:blue")
        arrow(U, P, "tab:red")
        ax.plot([vu, vu], [0, vm], ":", color="0.5", lw=0.8)
        ax.text(*(0.5 * (O + U) + [0, -0.07 * u]), f"u = {u:.1f}", ha="center", va="top")
        ax.text(*(0.5 * (O + P) + [0, 0.02 * u]), f"v = {T['v']:.1f}", color="tab:blue", ha="right", va="bottom")
        ax.text(*(0.5 * (U + P) + [0, 0.02 * u]), f"w = {T['w']:.1f}", color="tab:red", ha="left", va="bottom")
        ra, rb = 0.18 * u, 0.30 * u
        ax.add_patch(Arc(O, 2 * ra, 2 * ra, theta1=0, theta2=T["alpha"], color="tab:blue", lw=1))
        ax.add_patch(Arc(U, 2 * rb, 2 * rb, theta1=180 - T["beta"], theta2=180, color="tab:red", lw=1))
        ax.text(ra * 1.15 * math.cos(math.radians(0.5 * T["alpha"])), ra * 1.15 * math.sin(math.radians(0.5 * T["alpha"])),
                "α", color="tab:blue", fontsize=9)
        ax.text(u - rb * 1.1 * math.cos(math.radians(0.5 * T["beta"])), rb * 1.1 * math.sin(math.radians(0.5 * T["beta"])),
                "β", color="tab:red", fontsize=9, ha="right")
        txt = [f"v_m = {vm:.2f}", f"v_u = {vu:.2f}", f"α = {T['alpha']:.1f}°", f"β = {T['beta']:.1f}°"]
        if loc == "in":
            txt.append(f"β_blade = {T['beta_blade']:.1f}° (incid.)")
        else:
            Pb = np.array([T["vu_b"], vm])
            arrow(O, Pb, "tab:blue", ls="--", lw=1.0)
            arrow(U, Pb, "tab:red", ls="--", lw=1.0)
            txt += [f"no-slip: v_u = {T['vu_b']:.1f}", f"β_blade = {T['beta_blade']:.1f}°"]
        ax.text(0.02, 0.98, "\n".join(txt), transform=ax.transAxes, va="top", fontsize=8,
                bbox=dict(fc="w", ec="0.8", alpha=0.8))
        ax.set_title(f"{'INLET (LE)' if loc == 'in' else 'OUTLET (TE)'} – {T['name']}  (r = {T['r']:.1f} mm)", fontsize=10)
        x0, x1 = min(-0.22 * u, 1.3 * min(vu, T["vu_b"])), 1.1 * u
        yr = 0.8 * (x1 - x0)
        y0 = -0.18 * yr
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, max(y0 + yr, 1.5 * vm))
        ax.set_aspect("equal", adjustable="box") # true angles
        ax.set_xlabel("tangential [m/s]"); ax.set_ylabel("meridional [m/s]")
        ax.grid(alpha=.25)

    def plot_triangles(self, show=True, save=None):
        """Velocity triangles at LE (top) and TE (bottom) for hub / mid / shroud streamlines."""
        import matplotlib.pyplot as plt
        fig, axs = plt.subplots(2, 3, figsize=(17, 9))
        for row, loc in enumerate(("in", "out")):
            for col, T in enumerate(self.tri[loc]):
                self._draw_triangle(axs[row, col], T, loc)
        fig.suptitle("Velocity triangles  (u: black, v: blue, w: red; dashed = blade-metal / no-slip)")
        fig.tight_layout()
        if save:
            fig.savefig(save, dpi=130)
        if show:
            plt.show()
        return fig

    def plot_all(self, show=True, save_prefix=None):
        s = (lambda n: f"{save_prefix}_{n}.png") if save_prefix else (lambda n: None)
        return (self.plot(show=False, save=s("overview")),
                self.plot_flow(show=False, save=s("flow")),
                self.plot_triangles(show=False, save=s("triangles")))

    # cad
    def _section(self, i, t0, ang0=0.0):
        p = self.p
        s = self.str[i]
        u = 0.5 * (1 - np.cos(np.pi * np.linspace(0, 1, p.n_chord))) # cosine clustering
        t = t0 + (self.t_end - t0) * u
        ip = lambda a: np.interp(t, self.t, a)
        r, z = ip(s["r"]), ip(s["z"])
        th, beta = ip(s["theta"]) + ang0, ip(s["beta"])
        if i == 0: # into the hub
            dz, dr = -p.root_penetration * ip(self.nrm_h[:, 0]), -p.root_penetration * ip(self.nrm_h[:, 1])
        elif i == len(self.str) - 1: # into the shroud, or off the casing by the tip clearance
            k = -p.root_penetration if p.shrouded else p.tip_clearance
            dz, dr = k * ip(self.nrm_s[:, 0]), k * ip(self.nrm_s[:, 1])
        else:
            dz = dr = 0.0
        z, r = z + dz, r + dr
        e = 0.04 # elliptical LE
        tf = np.where(u < e, np.sqrt(np.clip(1 - (1 - u / e) ** 2, 0, 1)), 1.0)
        tf = np.maximum(tf, 0.25)
        dth = 0.5 * p.blade_thickness * tf / (r * np.maximum(np.abs(np.sin(beta)), 0.25))
        xyz = lambda a: np.column_stack([r * np.cos(a), r * np.sin(a), z])
        return xyz(th + self.dir * dth), xyz(th - self.dir * dth) # PS, SS

    @staticmethod
    def _wire(ps, ss):
        V = lambda a: [cq.Vector(*map(float, q)) for q in a]
        e1 = cq.Edge.makeSpline(V(ss))
        e2 = cq.Edge.makeLine(cq.Vector(*map(float, ss[-1])), cq.Vector(*map(float, ps[-1])))
        e3 = cq.Edge.makeSpline(V(ps[::-1]))
        e4 = cq.Edge.makeLine(cq.Vector(*map(float, ps[0])), cq.Vector(*map(float, ss[0])))
        return cq.Wire.assembleEdges([e1, e2, e3, e4])

    def _blade(self, t0):
        wires = [self._wire(*self._section(i, t0)) for i in range(len(self.str))]
        solid = cq.Solid.makeLoft(wires, False)
        if solid.Volume() < 0:
            solid = cq.Solid(solid.wrapped.Reversed())
        return solid

    def _hub_solid(self):
        p = self.p
        rb = p.bore_diameter / 2
        if rb >= self.r1h:
            raise ValueError("bore_diameter must be smaller than the hub diameter at the inlet.")
        pts = [(float(r), float(z)) for z, r in self.H] # (x=r, y=z) in XZ plane
        top = self.L + p.hub_thickness
        wp = (cq.Workplane("XZ").moveTo(rb, 0).lineTo(*pts[0])
              .spline(pts[1:], includeCurrent=True)
              .lineTo(p.d2 / 2, top).lineTo(rb, top).close())
        return wp.revolve(360, (0, 0, 0), (0, 1, 0)).val()

    def _shroud_solid(self):
        p = self.p
        Tz, Tr = _dbez(self.Ps, self.t).T
        n = np.column_stack([-Tr, Tz]) # perpendicular (z, r)
        n /= np.hypot(n[:, 0], n[:, 1])[:, None]
        flip = -np.sign(np.sum(n * (self.S - self.H), axis=1)) # pointing awat from hub
        n *= -np.where(flip == 0, 1, flip)[:, None]
        O = self.S + p.shroud_thickness * n
        pin = [(float(r), float(z)) for z, r in self.S]
        pout = [(float(r), float(z)) for z, r in O]
        lip = p.inlet_lip
        z_lip = float(self.S[0, 0]) - lip # lip starts upstream of the shroud LE point
        wp = cq.Workplane("XZ")
        wp = wp.moveTo(pin[0][0], z_lip).lineTo(*pin[0]) if lip > 0 else wp.moveTo(*pin[0])
        wp = wp.spline(pin[1:], includeCurrent=True).lineTo(*pout[-1])
        wp = wp.spline(pout[::-1][1:], includeCurrent=True)
        if lip > 0:
            wp = wp.lineTo(pout[0][0], z_lip)
        return wp.close().revolve(360, (0, 0, 0), (0, 1, 0)).val()

    def build_cad(self):
        """get impeller cad or compound with blades"""
        p = self.p
        axis0, axis1 = cq.Vector(0, 0, 0), cq.Vector(0, 0, 1)
        pitch_deg = 360.0 / p.n_blades

        main = self._blade(0.0)
        blades = [main.rotate(axis0, axis1, k * pitch_deg) for k in range(p.n_blades)]
        if p.splitters and p.num_splitters_per_blade > 0:
            spl = self._blade(self.t_s)
            for k in range(p.n_blades):
                for o in self.splitter_offsets():
                    blades.append(spl.rotate(axis0, axis1, k * pitch_deg + math.degrees(o)))

        parts = [self._hub_solid()]
        if p.shrouded:
            parts.append(self._shroud_solid())

        if not p.perform_union:
            return cq.Workplane("XY").newObject([cq.Compound.makeCompound(parts + blades)])
        res = cq.Workplane("XY").newObject([parts[0]])
        for extra in parts[1:]:
            res = res.union(cq.Workplane("XY").newObject([extra]))
        return res.union(cq.Workplane("XY").newObject([cq.Compound.makeCompound(blades)]))

if __name__ == "__main__":

    output_dir = "testing_outputs"
    os.makedirs(output_dir, exist_ok=True)

    fuse = True

    params = ImpellerParams(
        rpm=40000, flow_rate=0.001775989, desired_head=236.22,
        n_v=1, # b/c shrouded
        n_h=0.7, n_m=0.95,
        d1=20, d2=48.6156, bore_diameter=10, d1_hub=12,
        n_blades=5, blade_thickness=1.5,
        root_penetration=0.1,
        shrouded=True, shroud_thickness=1,
        hub_thickness=1.2,
        hub_handles=(0.5, 0.5), shroud_handles=(0.5, 0.5),
        # LE: shroud 2 mm upstream of the hub, slightly swept-back bulge in the middle
        le_shroud_offset=2.0, le_p1=(0.33, 0.10), le_p2=(0.67, 0.10), le_blend=0.3,
        loading_type="aft",
        inlet_swirl_model="free_vortex", v1_t=10.0,
        splitters=True, splitter_start=0.8, num_splitters_per_blade=1,
        perform_union=fuse
    )
    imp = Impeller(params).solve()
    imp.summary()
    imp.plot_all(show=False, save_prefix=f"{output_dir}/impeller")
    model = imp.build_cad()

    cq.exporters.export(model, f"{output_dir}/impeller{'_fused' if fuse else ''}.step")