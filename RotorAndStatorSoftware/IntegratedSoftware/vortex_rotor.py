"""
Supersonic rotor blade with free-vortex passage flow, designed by the Method of Characteristics.

Conventions (blade-to-blade plane, all angles from the AXIAL direction)
  x  axial,  y  tangential (direction of blade motion u)
  flow angle  theta  measured from +x toward +y.
  Relative inlet flow  theta_in  = +beta2   (w_y > 0)
  Relative outlet flow theta_out = -beta3   (turns toward -y, centre of curvature on -y side)
  "Lower" surface = PRESSURE side (concave, outer radius of the vortex, LOW Mach)
  "Upper" surface = SUCTION side (convex, inner radius of the vortex, HIGH Mach)
  Blades are stacked in +y with pitch s = 2*pi*r_mean/N.
  The passage studied is bounded above by the pressure side of blade 0 and below by the
  suction side of blade -1 (= suction side of blade 0 shifted by -s).

Passage structure (one passage, flow left -> right)
  uniform inlet --[inlet transition]--> free vortex (V*r = const) --[outlet transition]--> uniform outlet
  * pressure wall  : circular compression arc (simple wave region) -> vortex arc -> mirrored arc
  * suction wall   : straight run -> MOC expansion curve (Goursat region) -> vortex arc -> mirrored curve -> straight run
  The vortex scale (radii) follows from mass conservation, the arc radius of the pressure-side
  transition from the requirement that the first right-running Mach line leaving the start of the
  suction-side curve lands exactly at the end of the pressure-side arc (no reflected waves).
  The outlet transition is the exact mirror image (x -> -x, flow reversed) of the inlet transition.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path
from matplotlib.tri import Triangulation
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import LinearNDInterpolator
from scipy.optimize import brentq

D2R = np.pi / 180.0


# =============================================================================
#  Parameters / results
# =============================================================================
@dataclass
class RotorParams:
    # geometry
    chord: float = 0.130               # [m] straight LE-TE distance (target when machs are solved for)
    r_mean: float = 0.150              # [m]
    n_blades: int = 40
    edge_radius: float = 2.0e-4        # [m] LE/TE round radius for the "real" blade
    # stator exit / rotor inlet (absolute -> relative)
    alpha2_deg: float = 70.0
    u: float = 611.0                   # [m/s]
    v2: float = 1300.0                 # [m/s]
    M2: float = 3.0
    beta2_deg: Optional[float] = None  # overrides (otherwise from the velocity triangle)
    w2: Optional[float] = None
    M2_rel: Optional[float] = None
    # outlet
    impulse: bool = True               # True: beta3 = beta2, M3_rel = M2_rel, w3 = w2
    beta3_deg: Optional[float] = None
    M3_rel: Optional[float] = None
    w3: Optional[float] = None
    enforce_continuity: bool = True    # outlet Mach from mass continuity (needed for a closed passage)
    # gas
    gamma: float = 1.4
    # inlet shock
    use_oblique_shock_inlet: bool = False
    shock_deflection_deg: float = 4.0  # flow deflection of the LE oblique shock (incidence), used if flag True
    # vortex-flow wall Mach numbers (None -> solved)
    M_pressure: Optional[float] = None  # pressure-side (lower surface) Mach in the vortex region
    M_suction: Optional[float] = None   # suction-side (upper surface) Mach in the vortex region
    pressure_mach_ratio: float = 0.85   # default M_pressure = ratio * min(M_in, M_out)
    # numerics
    n_char: int = 24                    # characteristics per family in each transition
    n_arc: int = 80                     # points per circular arc


@dataclass
class Transition:
    """Inlet-type transition (standard orientation, origin at the pressure-side start A)."""
    M_u: float; theta_u: float; M_p: float; M_s: float
    nu_u: float; nu_p: float; nu_s: float
    dp: float; dnu: float
    R_arc: float; r_p: float; r_s: float; Gamma: float
    N: int
    arc: np.ndarray; arc_nu: np.ndarray        # pressure transition arc A->U0
    PL: np.ndarray; U0: np.ndarray; C: np.ndarray
    theta_p0: float                             # flow angle at U0 (global)
    X: np.ndarray; Y: np.ndarray; TH: np.ndarray; NU: np.ndarray   # (a, j) grid
    Wup: np.ndarray                             # upper wall point of each C- line, a=0..N
    wall_mismatch: float = 0.0

    @property
    def wall(self):                              # lower wall points P_L ... L0, k=0..N
        k = np.arange(self.N + 1)
        return np.c_[self.X[self.N - k, k], self.Y[self.N - k, k]]

    @property
    def wall_nu(self):
        k = np.arange(self.N + 1)
        return self.NU[self.N - k, k]


@dataclass
class RotorResult:
    params: RotorParams
    pitch: float
    theta_in: float; theta_out: float
    M_free: float; M_in: float; M_out: float; M_out_user: float
    beta2: float; beta3: float; w2: float; a2_rel: float
    M_p: float; M_s: float
    T_in: Transition; T_out: Transition
    alpha_U: float; alpha_L: float
    center: np.ndarray; TE: np.ndarray
    chord: float; stagger_deg: float
    pressure: np.ndarray; pressure_M: np.ndarray
    suction: np.ndarray; suction_M: np.ndarray
    key_points: dict
    shock: dict
    real: Optional[dict] = None
    notes: list = field(default_factory=list)


# =============================================================================
#  Gas dynamics helpers
# =============================================================================
def prandtl_meyer(M, g):
    M = np.asarray(M, float)
    k = (g + 1) / (g - 1)
    return np.sqrt(k) * np.arctan(np.sqrt((M ** 2 - 1) / k)) - np.arctan(np.sqrt(M ** 2 - 1))


def mach_from_nu(nu, g):
    """Inverse Prandtl-Meyer (vectorised bisection)."""
    nu = np.asarray(nu, float)
    lo = np.ones_like(nu)
    hi = np.full_like(nu, 80.0)
    for _ in range(55):
        mid = 0.5 * (lo + hi)
        below = prandtl_meyer(mid, g) < nu
        lo = np.where(below, mid, lo)
        hi = np.where(below, hi, mid)
    out = 0.5 * (lo + hi)
    return float(out) if out.ndim == 0 else out


def mach_angle(M):
    return np.arcsin(1.0 / np.asarray(M, float))


def flux_fn(M, g):
    """rho*V/(rho0*a0) as function of Mach number."""
    return M * (1 + 0.5 * (g - 1) * M ** 2) ** (-(g + 1) / (2 * (g - 1)))


def phi_V(M, g):
    """V / a0 (local velocity over stagnation sound speed)."""
    return M / np.sqrt(1 + 0.5 * (g - 1) * M ** 2)


def mach_from_flux(F, g):
    """Supersonic root of flux_fn(M) = F."""
    if F > flux_fn(1.0, g):
        raise ValueError("Requested mass flux exceeds the choked value.")
    return brentq(lambda M: flux_fn(M, g) - F, 1.0, 60.0)


def oblique_shock(M1, delta, g):
    """Weak oblique shock for flow deflection delta [rad]. Returns None if detached."""
    mu = np.arcsin(1 / M1)

    def d_of_b(b):
        return np.arctan(2 / np.tan(b) * (M1 ** 2 * np.sin(b) ** 2 - 1)
                         / (M1 ** 2 * (g + np.cos(2 * b)) + 2))
    bs = np.linspace(mu + 1e-6, np.pi / 2 - 1e-6, 4000)
    ds = d_of_b(bs)
    i = int(np.argmax(ds))
    d_max = ds[i]
    if delta > d_max:
        return dict(attached=False, delta_max=d_max)
    b = brentq(lambda x: d_of_b(x) - delta, mu + 1e-9, bs[i])
    Mn1 = M1 * np.sin(b)
    Mn2 = np.sqrt((1 + 0.5 * (g - 1) * Mn1 ** 2) / (g * Mn1 ** 2 - 0.5 * (g - 1)))
    M2 = Mn2 / np.sin(b - delta)
    p_ratio = 1 + 2 * g / (g + 1) * (Mn1 ** 2 - 1)
    rho_ratio = (g + 1) * Mn1 ** 2 / ((g - 1) * Mn1 ** 2 + 2)
    p0_ratio = (rho_ratio ** (g / (g - 1))) * (((g + 1) / (2 * g * Mn1 ** 2 - (g - 1))) ** (1 / (g - 1)))
    return dict(attached=True, beta=b, M2=M2, p_ratio=p_ratio, p0_ratio=p0_ratio, delta_max=d_max)


def billig_cylinder(M, R, eta):
    """Detached bow shock of a cylinder of radius R (Billig 1967). Returns xi (upstream, from centre)."""
    delta = 0.386 * np.exp(4.67 / M ** 2) * R
    Rc = 1.386 * np.exp(1.8 / (M - 1) ** 0.75) * R
    beta = np.arcsin(1 / M)
    xi = R + delta - Rc / np.tan(beta) ** 2 * (np.sqrt(1 + (eta * np.tan(beta) / Rc) ** 2) - 1)
    return xi, delta, Rc


# =============================================================================
#  Small geometry helpers
# =============================================================================
def e_(a):
    a = np.asarray(a, float)
    return np.stack([np.cos(a), np.sin(a)], axis=-1)


def n_(a):
    a = np.asarray(a, float)
    return np.stack([-np.sin(a), np.cos(a)], axis=-1)


def rot(p, t):
    c, s = np.cos(t), np.sin(t)
    p = np.asarray(p, float)
    return np.stack([c * p[..., 0] - s * p[..., 1], s * p[..., 0] + c * p[..., 1]], axis=-1)


def line_intersect(P0, d0, P1, d1):
    """P0 + t0 d0 = P1 + t1 d1 -> (t0, t1)."""
    Amat = np.array([[d0[0], -d1[0]], [d0[1], -d1[1]]])
    return np.linalg.solve(Amat, np.asarray(P1) - np.asarray(P0))


def polyline_len(p):
    return np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]


# =============================================================================
#  Inlet-type transition: uniform flow -> free vortex   (local frame: flow along +x)
# =============================================================================
def design_transition(M_u, theta_u, M_p, M_s, s, g, N) -> Transition:
    nu_u, nu_p, nu_s = float(prandtl_meyer(M_u, g)), float(prandtl_meyer(M_p, g)), float(prandtl_meyer(M_s, g))
    if not (M_p < M_u < M_s):
        raise ValueError(f"Need M_pressure < M_uniform < M_suction  (got {M_p:.3f}, {M_u:.3f}, {M_s:.3f}).")
    dp, dnu = nu_u - nu_p, nu_s - nu_p
    s_n = s * np.cos(theta_u)
    mu_u = float(mach_angle(M_u))
    k = 0.5 * (g - 1)

    # ---- vortex scale from mass continuity:  rho V s_n = integral rho V dr  (V r = Gamma*a0)
    I, _ = quad(lambda M: 1.0 / (M * (1 + k * M * M) ** (g / (g - 1))), M_p, M_s)
    Gamma = flux_fn(M_u, g) * s_n / I
    r_p, r_s = Gamma / phi_V(M_p, g), Gamma / phi_V(M_s, g)

    # ---- pressure-wall simple-wave arc (circle of radius R turning by dp)
    def rhs(phi, y, R):
        M = mach_from_nu(nu_u - phi, g)
        mu = np.arcsin(1 / M)
        dmu = (1 + k * M * M) / (M * M - 1)
        sig = (R * np.sin(mu) - y[0] * (1 + dmu)) / np.sin(2 * mu)
        return [sig * np.cos(2 * mu) - R * np.cos(mu)]
    kw = dict(dense_output=True, rtol=1e-10, atol=1e-13)
    solA = solve_ivp(rhs, [0, dp], [1.0], args=(0.0,), **kw)
    solB = solve_ivp(rhs, [0, dp], [0.0], args=(1.0,), **kw)
    lam0 = s_n / np.sin(mu_u)
    R = -lam0 * solA.y[0, -1] / solB.y[0, -1]
    if not R > 0:
        raise ValueError("Pressure-side compression arc not realisable (try a smaller Mach drop M_in -> M_pressure).")
    lam = lambda ph: lam0 * solA.sol(ph)[0] + R * solB.sol(ph)[0]

    phis = dp * (1 - np.arange(N + 1) / N)                  # a = 0 ... N  (U0 ... A)
    Wl = np.c_[R * np.sin(phis), -R * (1 - np.cos(phis))]
    Mphi = mach_from_nu(nu_u - phis, g)
    lams = np.array([lam(p) for p in phis])
    if np.any(lams[:-1] < -1e-9 * s_n):
        raise ValueError("Compression waves coalesce (shock) before the pressure arc ends; reduce M_in - M_pressure.")
    Ql = Wl + lams[:, None] * e_(-phis - mach_angle(Mphi))
    U0 = Wl[0]
    th_p0 = -dp
    C = U0 + r_p * np.array([np.sin(th_p0), -np.cos(th_p0)])

    # ---- Goursat grid  G(a, j)
    Kp = nu_u - 2 * phis                                     # theta + nu on C-_a
    nuV = nu_p + np.arange(N + 1) * dnu / N
    MV = mach_from_nu(nuV, g)
    alV = nuV - nu_p
    thV = th_p0 - alV
    Km = thV - nuV                                           # theta - nu on C+_j
    rV = Gamma / phi_V(MV, g)
    V = C + rV[:, None] * n_(th_p0 - alV)

    X = np.full((N + 1, N + 1), np.nan); Y = X.copy(); TH = X.copy(); NU = X.copy()
    for a in range(N + 1):                                   # j = 0 : left boundary (simple-wave C+)
        X[a, 0], Y[a, 0] = Ql[a]; TH[a, 0] = -phis[a]; NU[a, 0] = nu_u - phis[a]
    for j in range(N + 1):                                   # a = 0 : right boundary (vortex C-)
        X[0, j], Y[0, j] = V[j]; TH[0, j] = thV[j]; NU[0, j] = nuV[j]

    def state(a, j):
        th = 0.5 * (Kp[a] + Km[j]); nu_ = 0.5 * (Kp[a] - Km[j])
        return th, nu_, float(mach_angle(mach_from_nu(nu_, g)))
    for j in range(1, N + 1):
        # interior points
        for a in range(1, N - j):
            th, nu_, mu = state(a, j)
            A_ = (X[a, j - 1], Y[a, j - 1]); B_ = (X[a - 1, j], Y[a - 1, j])
            muA = mach_angle(mach_from_nu(NU[a, j - 1], g)); muB = mach_angle(mach_from_nu(NU[a - 1, j], g))
            dm = e_(0.5 * ((TH[a, j - 1] - muA) + (th - mu)))
            dpl = e_(0.5 * ((TH[a - 1, j] + muB) + (th + mu)))
            t0, _ = line_intersect(A_, dm, B_, dpl)
            P = np.array(A_) + t0 * dm
            X[a, j], Y[a, j], TH[a, j], NU[a, j] = P[0], P[1], th, nu_
        # wall point (a = N - j)
        aw = N - j
        th, nu_, mu = state(aw, j)
        A_ = (X[aw, j - 1], Y[aw, j - 1])
        muA = mach_angle(mach_from_nu(NU[aw, j - 1], g))
        dm = e_(0.5 * ((TH[aw, j - 1] - muA) + (th - mu)))
        Wp = (X[aw + 1, j - 1], Y[aw + 1, j - 1])
        dw = e_(0.5 * (TH[aw + 1, j - 1] + th))
        t0, _ = line_intersect(A_, dm, Wp, dw)
        P = np.array(A_) + t0 * dm
        if aw == 0:                                          # keep analytic end point, store mismatch
            mismatch = np.hypot(*(P - V[N])) / r_s
        else:
            X[aw, j], Y[aw, j], TH[aw, j], NU[aw, j] = P[0], P[1], th, nu_
    # arc samples (pressure)
    ph = np.linspace(dp, 0, 60)[::-1]
    arc = np.c_[R * np.sin(ph), -R * (1 - np.cos(ph))]
    arc_nu = nu_u - ph

    # ---- rotate everything to the real flow direction theta_u
    T = Transition(M_u, theta_u, M_p, M_s, nu_u, nu_p, nu_s, dp, dnu, R, r_p, r_s, Gamma, N,
                   rot(arc, theta_u), arc_nu, rot(Ql[-1], theta_u), rot(U0, theta_u), rot(C, theta_u),
                   theta_u + th_p0, rot(np.stack([X, Y], -1), theta_u)[..., 0],
                   rot(np.stack([X, Y], -1), theta_u)[..., 1], TH + theta_u, NU, rot(Wl, theta_u), mismatch)
    return T


# =============================================================================
#  Assembly of the blade
# =============================================================================
def _vortex_pt(C, r, th_p0, alpha):
    return C + np.asarray(r)[..., None] * n_(th_p0 - np.asarray(alpha))[...]


def _mirror(P, TE):
    P = np.asarray(P, float)
    return np.stack([TE[0] - P[..., 0], TE[1] + P[..., 1]], axis=-1)


def build_blade(p: RotorParams, th_in, th_out, M_in, M_out, M_p, M_s, N, pitch):
    g = p.gamma
    Ti = design_transition(M_in, th_in, M_p, M_s, pitch, g, N)
    To = design_transition(M_out, -th_out, M_p, M_s, pitch, g, N)
    alpha_U = (th_in - Ti.dp) - (th_out + To.dp)
    dnu = Ti.dnu
    alpha_L = alpha_U - 2 * dnu
    A0 = np.zeros(2)
    TE = np.array([Ti.C[0] + To.C[0], Ti.C[1] - To.C[1]])
    C = Ti.C
    th0 = Ti.theta_p0
    if alpha_L <= 0:
        raise ValueError(f"No room for the vortex arc: suction arc sweep {alpha_L / D2R:.2f} deg <= 0.")
    nar = p.n_arc
    sh = np.array([0.0, pitch])
    # --- pressure surface (blade 0 lower surface)
    a_up = np.linspace(0, alpha_U, nar)
    p_arc = _vortex_pt(C, Ti.r_p, th0, a_up)
    p_out = _mirror(To.arc, TE)[::-1]
    pressure = np.vstack([Ti.arc, p_arc[1:], p_out[1:]])
    pM = np.r_[mach_from_nu(Ti.arc_nu, g), np.full(len(p_arc) - 1, M_p), mach_from_nu(To.arc_nu, g)[::-1][1:]]
    # --- suction surface (blade 0 upper surface)
    L0 = _vortex_pt(C, Ti.r_s, th0, dnu)
    L0p = _vortex_pt(C, Ti.r_s, th0, alpha_U - dnu)
    a_lo = np.linspace(dnu, alpha_U - dnu, nar)
    s_arc = _vortex_pt(C, Ti.r_s, th0, a_lo)
    wall_i = Ti.wall[:-1] + sh
    wall_o = _mirror(To.wall[:-1], TE)[::-1] + sh
    lin1 = np.array([A0, Ti.PL + sh])
    lin2 = np.array([_mirror(To.PL, TE) + sh, TE])
    suction = np.vstack([lin1[:1], wall_i, s_arc + sh, wall_o, lin2[1:]])
    sM = np.r_[[M_in] * 1, mach_from_nu(Ti.wall_nu[:-1], g), np.full(len(s_arc), M_s),
               mach_from_nu(To.wall_nu[:-1], g)[::-1], M_out]
    # first/last points of wall_i/wall_o coincide with lin ends (P_L); fine for plotting
    kp = dict(A=A0, U0=Ti.U0, PL0=Ti.PL + sh, L0=L0 + sh, L0p=L0p + sh, U0p=_vortex_pt(C, Ti.r_p, th0, alpha_U),
              PLp0=_mirror(To.PL, TE) + sh, TE=TE, C=C, C_pitch_shifted=C + sh)
    return dict(Ti=Ti, To=To, alpha_U=alpha_U, alpha_L=alpha_L, TE=TE, C=C, th0=th0,
                pressure=pressure, pM=pM, suction=suction, sM=sM, kp=kp)


def _chord_of(p, th_in, th_out, M_in, M_out, M_p, M_s, pitch, N=10):
    try:
        b = build_blade(p, th_in, th_out, M_in, M_out, M_p, M_s, N, pitch)
    except Exception:
        return np.nan
    return float(np.hypot(*b['TE']))


# =============================================================================
#  Edge rounding (fillet of radius r tangent to both surfaces)
# =============================================================================
def _offset(pts, d, side):
    t = np.gradient(pts, axis=0)
    t /= np.hypot(t[:, 0], t[:, 1])[:, None]
    return pts + side * d * np.c_[-t[:, 1], t[:, 0]]


def _poly_cross(P, Q):
    p0, p1 = P[:-1], P[1:]; q0, q1 = Q[:-1], Q[1:]
    d1 = p1 - p0; d2 = q1 - q0
    den = d1[:, None, 0] * d2[None, :, 1] - d1[:, None, 1] * d2[None, :, 0]
    w = q0[None] - p0[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        t = (w[..., 0] * d2[None, :, 1] - w[..., 1] * d2[None, :, 0]) / den
        u = (w[..., 0] * d1[:, None, 1] - w[..., 1] * d1[:, None, 0]) / den
    ok = (t >= 0) & (t <= 1) & (u >= 0) & (u <= 1)
    if not ok.any():
        return None
    ii, jj = np.where(ok)
    k = np.argmin(ii + t[ii, jj] + jj + u[ii, jj])
    return ii[k], t[ii[k], jj[k]], jj[k], u[ii[k], jj[k]]


def _fillet_end(S, P, r, sideS, sideP):
    """S, P start at the sharp edge. Returns centre, tangent point on S, on P and their indices."""
    n = min(len(S), len(P), 400)
    So, Po = _offset(S[:n], r, sideS), _offset(P[:n], r, sideP)
    hit = _poly_cross(So, Po)
    if hit is None:
        return None
    i, t, j, u = hit
    c = So[i] + t * (So[i + 1] - So[i])
    St = S[i] + t * (S[i + 1] - S[i])
    Pt = P[j] + u * (P[j + 1] - P[j])
    return c, St, Pt, i + 1, j + 1


def round_edges(pressure, suction, r):
    le = _fillet_end(suction, pressure, r, -1, +1)
    te = _fillet_end(suction[::-1], pressure[::-1], r, +1, -1)
    if le is None or te is None:
        return None
    cL, StL, PtL, iS, iP = le
    cT, StT, PtT, jS, jP = te

    def arc(c, a0, a1, n=40):
        a1 = a1 if a1 > a0 else a1 + 2 * np.pi
        a = np.linspace(a0, a1, n)
        return c + r * e_(a)
    ang = lambda c, q: np.arctan2(q[1] - c[1], q[0] - c[0])
    le_arc = arc(cL, ang(cL, StL), ang(cL, PtL))              # suction -> around front -> pressure
    te_arc = arc(cT, ang(cT, PtT), ang(cT, StT))              # pressure -> around back -> suction
    P_real = np.vstack([PtL, pressure[iP:len(pressure) - jP]])
    S_real = np.vstack([StL, suction[iS:len(suction) - jS]])
    P_real = np.vstack([P_real, PtT]); S_real = np.vstack([S_real, StT])
    outline = np.vstack([P_real, te_arc[1:], S_real[::-1][1:], le_arc[1:]])
    return dict(P=P_real, S=S_real, le_arc=le_arc, te_arc=te_arc, cLE=cL, cTE=cT, outline=outline)


# =============================================================================
#  Main design driver
# =============================================================================
def design_rotor(p: RotorParams, verbose=True) -> RotorResult:
    g = p.gamma
    notes = []
    pitch = 2 * np.pi * p.r_mean / p.n_blades
    a2 = p.v2 / p.M2
    wx = p.v2 * np.cos(p.alpha2_deg * D2R)
    wy = p.v2 * np.sin(p.alpha2_deg * D2R) - p.u
    beta2 = np.arctan2(wy, wx) if p.beta2_deg is None else p.beta2_deg * D2R
    w2 = np.hypot(wx, wy) if p.w2 is None else p.w2
    M2r = w2 / a2 if p.M2_rel is None else p.M2_rel
    if p.impulse:
        beta3, M3r = beta2, M2r
    else:
        if p.beta3_deg is None or p.M3_rel is None:
            raise ValueError("non-impulse design needs beta3_deg and M3_rel")
        beta3, M3r = p.beta3_deg * D2R, p.M3_rel
    # --- inlet design state
    th_free = beta2
    shock = dict(kind='none')
    if p.use_oblique_shock_inlet and p.shock_deflection_deg > 0:
        osk = oblique_shock(M2r, p.shock_deflection_deg * D2R, g)
        if osk['attached']:
            M_in, th_in = osk['M2'], beta2 - p.shock_deflection_deg * D2R
            shock = dict(kind='oblique', beta=osk['beta'], M2=osk['M2'], p_ratio=osk['p_ratio'],
                         p0_ratio=osk['p0_ratio'], delta=p.shock_deflection_deg * D2R)
        else:
            dmax = osk['delta_max']
            M_in, th_in = M2r, beta2
            shock = dict(kind='bow', delta_max=dmax, delta=p.shock_deflection_deg * D2R)
            notes.append(f"Requested deflection {p.shock_deflection_deg:.1f} deg exceeds the detachment limit "
                         f"{dmax / D2R:.1f} deg: bow shock. Oblique relations are invalid, so the passage inlet "
                         f"state falls back to the free-stream M={M_in:.3f}.")
        if not M_in > 1.05:
            raise ValueError("Post-shock inlet Mach number is not supersonic enough for the MOC design.")
    else:
        M_in, th_in = M2r, beta2
    th_out = -beta3
    # --- outlet Mach from continuity (closed periodic passage)
    F = flux_fn(M_in, g) * np.cos(th_in) / np.cos(th_out)
    M_cont = mach_from_flux(F, g)
    if abs(M_cont - M3r) > 0.01 * M3r:
        notes.append(f"Given M3_rel={M3r:.3f} is inconsistent with mass continuity (pitch fixed); continuity gives {M_cont:.3f}."
                     + ("  Using the continuity value." if p.enforce_continuity else "  Using the given value (passage will not close exactly)."))
    M_out = M_cont if p.enforce_continuity else M3r
    N = p.n_char

    # --- wall Mach numbers
    Mlo = min(M_in, M_out)
    Mhi = max(M_in, M_out)
    dth = th_in - th_out

    def alpha_L_of(Mp, Ms):
        nu = lambda M: float(prandtl_meyer(M, g))
        return dth - (nu(M_in) - nu(Mp)) - (nu(M_out) - nu(Mp)) - 2 * (nu(Ms) - nu(Mp))

    if p.M_pressure is not None and p.M_suction is not None:
        M_p, M_s = p.M_pressure, p.M_suction
    else:
        if p.M_suction is not None:
            raise ValueError("Give both M_pressure and M_suction, only M_pressure, or neither.")
        M_p = p.M_pressure if p.M_pressure is not None else max(1.05, p.pressure_mach_ratio * Mlo)
        M_lo = Mhi * 1.03
        # largest M_s that still leaves >= 3 deg of suction-side vortex arc
        f = lambda Ms: alpha_L_of(M_p, Ms) - 3 * D2R
        if f(M_lo) <= 0:
            raise ValueError("Total turning too small for this M_pressure: lower M_pressure or raise inlet Mach number.")
        M_hi = 40.0
        M_max = brentq(f, M_lo, M_hi) if f(M_hi) < 0 else M_hi
        grid = np.linspace(M_lo, M_max, 14)
        ch = np.array([_chord_of(p, th_in, th_out, M_in, M_out, M_p, m, pitch) for m in grid])
        good = np.isfinite(ch)
        if not good.any():
            raise ValueError("No feasible suction-side Mach number found (MOC construction failed everywhere).")
        sel = None
        for i in range(len(grid) - 1):
            if good[i] and good[i + 1] and (ch[i] - p.chord) * (ch[i + 1] - p.chord) <= 0:
                sel = i
                break
        if sel is not None:
            M_s = brentq(lambda m: _chord_of(p, th_in, th_out, M_in, M_out, M_p, m, pitch) - p.chord,
                         grid[sel], grid[sel + 1], xtol=1e-5)
        else:
            k = int(np.nanargmin(np.abs(ch - p.chord)))
            M_s = grid[k]
            notes.append(f"Target chord {p.chord * 1e3:.2f} mm not reachable with M_pressure={M_p:.3f}; "
                         f"achievable range {np.nanmin(ch) * 1e3:.2f}-{np.nanmax(ch) * 1e3:.2f} mm. Using closest.")
    b = build_blade(p, th_in, th_out, M_in, M_out, M_p, M_s, N, pitch)
    Ti, To = b['Ti'], b['To']
    mis = max(Ti.wall_mismatch, To.wall_mismatch)
    if mis > 3e-2:
        notes.append(f"MOC wall closure error {mis:.2e} r_s (increase n_char).")
    chord = float(np.hypot(*b['TE']))
    stagger = np.degrees(np.arctan2(b['TE'][1], b['TE'][0]))

    # --- shock geometry
    A0 = np.zeros(2)
    shock_geo = dict(shock)
    lower_wall = b['suction'] - np.array([0, pitch])
    if shock['kind'] == 'oblique':
        d = e_(th_free - shock['beta'])
        far = A0 + 3 * pitch * d
        hit = _poly_cross(np.array([A0, far]), lower_wall)
        if hit is not None:
            ii, t, _, _ = hit
            far = A0 + t * (far - A0)
        shock_geo['line'] = np.array([A0, far])
    shock_geo['th_free'] = th_free
    shock_geo['M_free'] = M2r

    res = RotorResult(p, pitch, th_in, th_out, M2r, M_in, M_out, M3r, beta2, beta3, w2, a2, M_p, M_s, Ti, To,
                      b['alpha_U'], b['alpha_L'], b['C'], b['TE'], chord, stagger, b['pressure'], b['pM'],
                      b['suction'], b['sM'], b['kp'], shock_geo, None, notes)
    res.th0 = b['th0']
    if p.edge_radius and p.edge_radius > 0:
        rr = round_edges(res.pressure, res.suction, p.edge_radius)
        res.real = rr
        if rr is None:
            notes.append("Edge rounding failed (radius too large for the local sliver thickness?).")
        else:
            if shock['kind'] != 'oblique':
                th = th_free
                R_n = p.edge_radius
                eta = np.linspace(-3 * pitch, 1.2 * pitch, 400)
                xi, dlt, Rc = billig_cylinder(M2r, R_n, eta)
                cL = rr['cLE']
                pts = cL + xi[:, None] * (-e_(th)) + eta[:, None] * n_(th)
                keep = xi > R_n * 0.5
                shock_geo['bow'] = pts[keep]
                shock_geo['standoff'] = dlt
    if verbose:
        print_rotor_report(res)
    return res


# =============================================================================
#  Report
# =============================================================================
def print_rotor_report(r: RotorResult):
    p = r.params
    dg = lambda x: np.degrees(x)
    print("=" * 66)
    print(" ROTOR VORTEX-FLOW BLADE (MOC)")
    print("=" * 66)
    print(f" pitch s = {r.pitch * 1e3:.3f} mm   (N={p.n_blades}, r_mean={p.r_mean * 1e3:.1f} mm)")
    print(f" beta2 = {dg(r.beta2):.2f} deg   w2 = {r.w2:.1f} m/s   M2_rel = {r.M_free:.3f}")
    print(f" beta3 = {dg(r.beta3):.2f} deg   M3_rel(given) = {r.M_out_user:.3f}   M_out(design) = {r.M_out:.3f}")
    print(f" inlet shock : {r.shock['kind']}", end="")
    if r.shock['kind'] == 'oblique':
        print(f"  (shock angle {dg(r.shock['beta']):.2f} deg, p2/p1={r.shock['p_ratio']:.3f}, p0 ratio={r.shock['p0_ratio']:.4f})")
    else:
        print()
    print(f" passage inlet : M = {r.M_in:.3f}, theta = {dg(r.theta_in):.2f} deg")
    print(f" vortex Mach   : pressure side {r.M_p:.3f}  /  suction side {r.M_s:.3f}")
    print(f" r_pressure = {r.T_in.r_p * 1e3:.3f} mm   r_suction = {r.T_in.r_s * 1e3:.3f} mm   (V*r = const)")
    print(f" pressure-side arcs: inlet R = {r.T_in.R_arc * 1e3:.3f} mm ({dg(r.T_in.dp):.2f} deg),"
          f" outlet R = {r.T_out.R_arc * 1e3:.3f} mm ({dg(r.T_out.dp):.2f} deg)")
    print(f" vortex sweep: pressure arc {dg(r.alpha_U):.2f} deg, suction arc {dg(r.alpha_L):.2f} deg")
    print(f" chord = {r.chord * 1e3:.3f} mm (target {p.chord * 1e3:.3f})   stagger = {r.stagger_deg:.2f} deg   solidity c/s = {r.chord / r.pitch:.3f}")
    print(f" MOC wall closure error: inlet {r.T_in.wall_mismatch:.1e}, outlet {r.T_out.wall_mismatch:.1e}  (x r_s)")
    for n in r.notes:
        print(" NOTE:", n)
    print("=" * 66)


# =============================================================================
#  Flow field (node cloud), characteristics, streamlines
# =============================================================================
def _passage_polygon(r: RotorResult, Lu, Ld):
    s = r.pitch
    sh = np.array([0, s])
    up = np.vstack([-Lu * e_(r.theta_in), r.pressure, r.TE + Ld * e_(r.theta_out)])
    low_w = r.suction - sh
    lo = np.vstack([low_w[0] - Lu * e_(r.theta_in), low_w, low_w[-1] + Ld * e_(r.theta_out)])
    return up, lo


def flow_field(r: RotorResult, Lu=None, Ld=None):
    g = r.params.gamma
    s = r.pitch
    Lu = 0.6 * s if Lu is None else Lu
    Ld = 0.6 * s if Ld is None else Ld
    Ti, To = r.T_in, r.T_out
    N = Ti.N
    pts, TH, MM = [], [], []

    def add(P, th, nu):
        pts.append(np.asarray(P).reshape(-1, 2)); TH.append(np.broadcast_to(th, len(pts[-1])).copy())
        MM.append(mach_from_nu(np.broadcast_to(nu, len(pts[-1])), g))

    def transition_cloud(T, mapf, thmap):
        # uniform region
        s_n = s * np.cos(T.theta_u)
        mu = float(mach_angle(T.M_u))
        Xl = np.linspace(-Lu - s * abs(np.sin(T.theta_u)) - 0.05 * s, s_n / np.tan(mu), 40)
        Yl = np.linspace(-s_n, 0, 14)
        XX, YY = np.meshgrid(Xl, Yl)
        keep = XX <= np.where(YY < 0, -YY / np.tan(mu), 0) + 1e-12
        Pl = rot(np.c_[XX[keep], YY[keep]], T.theta_u)
        add(mapf(Pl), thmap(T.theta_u), T.nu_u)
        # simple-wave region (C- lines from the arc to the C+ boundary)
        for a in range(N + 1):
            for f in np.linspace(0, 1, 6):
                P = (1 - f) * T.Wup[a] + f * np.array([T.X[a, 0], T.Y[a, 0]])
                add(mapf(P), thmap(T.TH[a, 0]), T.NU[a, 0])
        ok = ~np.isnan(T.X)
        add(mapf(np.c_[T.X[ok], T.Y[ok]]), thmap(T.TH[ok]), T.NU[ok])

    ident = lambda P: P
    transition_cloud(Ti, ident, lambda t: t)
    transition_cloud(To, lambda P: _mirror(P, r.TE), lambda t: -np.asarray(t))
    # vortex region
    nur = np.linspace(Ti.nu_p, Ti.nu_s, 30)
    Mr = mach_from_nu(nur, g)
    rr = Ti.Gamma / phi_V(Mr, g)
    aL = r.alpha_U - Ti.dnu
    for nu_, r_ in zip(nur, rr):
        a0 = nu_ - Ti.nu_p
        a1 = aL + Ti.nu_s - nu_
        al = np.linspace(a0, a1, 70)
        P = _vortex_pt(r.center, r_, r.th0, al)
        add(P, r.th0 - al, nu_)
    P = np.vstack(pts); th = np.concatenate(TH); M = np.concatenate(MM)
    up, lo = _passage_polygon(r, Lu, Ld)
    poly = np.vstack([up, lo[::-1]])
    return dict(P=P, theta=th, M=M, poly=poly, up=up, lo=lo, Lu=Lu, Ld=Ld)


def trace_streamlines(r: RotorResult, ff, n=9, f0=0.06):
    interp = LinearNDInterpolator(ff['P'], ff['theta'])
    path = Path(ff['poly'])
    a = ff['up'][0]; b = ff['lo'][0]
    ds = r.pitch / 120.0
    out = []
    for f in np.linspace(f0, 1 - f0, n):
        x = a + f * (b - a)
        line = [x.copy()]
        for _ in range(5000):
            th1 = interp(*x)
            if th1 is None or np.isnan(th1):
                break
            xm = x + 0.5 * ds * e_(th1)
            th2 = interp(*xm)
            if np.isnan(th2):
                break
            x = x + ds * e_(th2)
            if not path.contains_point(x):
                break
            line.append(x.copy())
            if x[0] > r.TE[0] + ff['Ld'] * abs(np.cos(r.theta_out)) * 0.98:
                break
        out.append(np.array(line))
    return out


def characteristic_lines(r: RotorResult):
    """Returns (cminus_lines, cplus_lines) in global coordinates."""
    g = r.params.gamma
    Ti, To = r.T_in, r.T_out
    N = Ti.N
    cm, cp = [], []

    def grid_lines(T, mapf, swap):
        mm, pp = [], []
        for a in range(N + 1):
            l = [T.Wup[a]] + [[T.X[a, j], T.Y[a, j]] for j in range(0, N - a + 1)]
            mm.append(mapf(np.array(l)))
        for j in range(N + 1):
            l = [[T.X[a, j], T.Y[a, j]] for a in range(N - j, -1, -1)]
            pp.append(mapf(np.array(l)))
        return (pp, mm) if swap else (mm, pp)
    a_, b_ = grid_lines(Ti, lambda P: P, False); cm += a_; cp += b_
    a_, b_ = grid_lines(To, lambda P: _mirror(P, r.TE), True); cm += a_; cp += b_
    # analytic vortex characteristics
    nup, nus, dn = Ti.nu_p, Ti.nu_s, Ti.dnu
    h = 2 * dn / N
    aU, aL = r.alpha_U, r.alpha_U - dn
    th0 = r.th0
    rad = lambda nu_: Ti.Gamma / phi_V(mach_from_nu(nu_, g), g)
    a0s = [i * h for i in range(1, int((aU - 2 * dn) / h) + 1)] + [aU - j * h for j in range(0, N + 1)]
    for a0 in a0s:
        nu_end = min(nus, 0.5 * (aL + nus + nup - a0))
        if nu_end <= nup + 1e-9:
            continue
        nu_ = np.linspace(nup, nu_end, 30)
        cm.append(_vortex_pt(r.center, rad(nu_), th0, a0 + nu_ - nup))
    ass = [aL - i * h for i in range(0, int((aL - dn) / h) + 1)]
    for as_ in ass:
        nu_ = np.linspace(nus, nup, 30)
        cp.append(_vortex_pt(r.center, rad(nu_), th0, as_ + nus - nu_))
    return cm, cp


# =============================================================================
#  Plotting
# =============================================================================
def _outline_ideal(r):
    return np.vstack([r.pressure, r.suction[::-1]])


def plot_blade_geometry(r: RotorResult, n_blades_shown=3, show=True):
    s = r.pitch
    fig, axes = plt.subplots(1, 2 if r.real else 1, figsize=(15, 8), squeeze=False)
    axes = axes[0]
    kp = r.key_points
    for ax, mode in zip(axes, ['ideal', 'real']):
        for k in range(-(n_blades_shown // 2), n_blades_shown // 2 + 1):
            sh = np.array([0, k * s])
            if mode == 'ideal':
                o = _outline_ideal(r)
                ax.fill(*(o + sh).T, fc='0.85', ec='k', lw=1.2)
            else:
                ax.fill(*(r.real['outline'] + sh).T, fc='0.85', ec='k', lw=1.2)
        ax.plot(*r.pressure.T, color='tab:red', lw=1.8, label='pressure (lower) surface')
        ax.plot(*r.suction.T, color='tab:blue', lw=1.8, label='suction (upper) surface')
        for name in ['A', 'U0', 'U0p', 'TE']:
            ax.plot(*kp[name], 'ro', ms=4)
        for name in ['PL0', 'L0', 'L0p', 'PLp0']:
            ax.plot(*kp[name], 'bs', ms=4)
        ax.plot(*r.center, 'k+', ms=10)
        ax.plot(*(r.center + np.array([0, s])), 'k+', ms=10)
        sk = r.shock
        if mode == 'ideal' and sk['kind'] == 'oblique':
            ax.plot(*sk['line'].T, color='m', lw=2, label=f"oblique shock ({np.degrees(sk['beta']):.1f}°)")
        if mode == 'ideal' and sk['kind'] == 'bow':
            ax.annotate("bow shock (detached) – see real LE", kp['A'], color='m')
        if mode == 'real' and 'bow' in sk:
            ax.plot(*sk['bow'].T, color='m', lw=2, label='bow shock (Billig)')
        if mode == 'real' and sk['kind'] == 'oblique':
            ax.plot(*sk['line'].T, color='m', lw=1, ls='--', label='oblique shock (sharp-LE estimate)')
        ax.set_aspect('equal'); ax.grid(alpha=.3)
        ax.set_title(f"{mode.upper()} geometry" + ("" if mode == 'ideal' else f"  (edge radius {r.params.edge_radius * 1e3:.2f} mm)"))
        ax.set_xlabel('axial x [m]'); ax.set_ylabel('tangential y [m]')
        ax.legend(loc='best', fontsize=8)
    fig.suptitle(f"chord {r.chord * 1e3:.2f} mm, pitch {s * 1e3:.2f} mm, M_p={r.M_p:.2f}, M_s={r.M_s:.2f}")
    fig.tight_layout()
    if show:
        plt.show()
    return fig


def plot_flow_field(r: RotorResult, show=True, n_stream=9):
    ff = flow_field(r)
    tri = Triangulation(ff['P'][:, 0], ff['P'][:, 1])
    cent = ff['P'][tri.triangles].mean(axis=1)
    inside = Path(ff['poly']).contains_points(cent)
    tri.set_mask(~inside)
    s = r.pitch
    fig, ax = plt.subplots(figsize=(13, 9))
    cs = ax.tricontourf(tri, ff['M'], levels=30, cmap='turbo')
    cb = fig.colorbar(cs, ax=ax, shrink=.7); cb.set_label('Mach number (relative)')
    cm, cp = characteristic_lines(r)
    for l in cm:
        ax.plot(*np.asarray(l).T, color='navy', lw=.5, alpha=.8)
    for l in cp:
        ax.plot(*np.asarray(l).T, color='darkred', lw=.5, alpha=.8)
    ax.plot([], [], color='navy', lw=1, label='C− (left-running) characteristics')
    ax.plot([], [], color='darkred', lw=1, label='C+ (right-running) characteristics')
    for sl in trace_streamlines(r, ff, n=n_stream):
        ax.plot(*sl.T, color='w', lw=1.3)
    ax.plot([], [], color='w', lw=1.5, label='streamlines')
    for k, sh in [(0, np.array([0, 0])), (-1, np.array([0, -s]))]:
        o = _outline_ideal(r) + sh
        ax.fill(*o.T, fc='0.8', ec='k', lw=1.4, zorder=5)
        if r.real:
            ax.plot(*(r.real['outline'] + sh).T, 'w--', lw=.9, zorder=6)
    sk = r.shock
    if sk['kind'] == 'oblique':
        ax.plot(*sk['line'].T, color='m', lw=2.5, zorder=7, label=f"oblique shock ({np.degrees(sk['beta']):.1f}°)")
    if 'bow' in sk:
        ax.plot(*sk['bow'].T, color='m', lw=2.5, ls='-' if sk['kind'] != 'oblique' else ':', zorder=7, label='bow shock (Billig, real LE)')
    ax.set_aspect('equal')
    pts = ff['poly']
    ax.set_xlim(pts[:, 0].min() - .05 * s, pts[:, 0].max() + .05 * s)
    ax.set_ylim(pts[:, 1].min() - .2 * s, pts[:, 1].max() + .2 * s)
    ax.set_title('Blade passage: Mach distribution, characteristics, streamlines, shock')
    ax.set_xlabel('axial x [m]'); ax.set_ylabel('tangential y [m]')
    ax.legend(loc='upper right', fontsize=8)
    fig.tight_layout()
    if show:
        plt.show()
    return fig


def plot_wall_mach(r: RotorResult, show=True):
    fig, ax = plt.subplots(figsize=(8, 4))
    sp = polyline_len(r.pressure); ss = polyline_len(r.suction)
    ax.plot(sp / sp[-1], r.pressure_M, 'r', label='pressure surface')
    ax.plot(ss / ss[-1], r.suction_M, 'b', label='suction surface')
    ax.set_xlabel('normalised surface length'); ax.set_ylabel('wall Mach number'); ax.grid(alpha=.3); ax.legend()
    ax.set_title('Surface Mach distribution (isentropic, MOC)')
    fig.tight_layout()
    if show:
        plt.show()
    return fig


# =============================================================================
if __name__ == "__main__":
    params = RotorParams(
        chord=0.130, r_mean=0.150, n_blades=40, edge_radius=2e-4,
        alpha2_deg=70.0, u=611.0, v2=1300.0, M2=3.0,
        impulse=True,
        use_oblique_shock_inlet=True, shock_deflection_deg=4.0,
    )


    # u = 177.029
    # v2
    # alpha_2 = 51.37
    # params = RotorParams(
    #     chord=0.01, r_mean=0.0483, n_blades=48, edge_radius=0.0001785,
    #     alpha2_deg=51.37, u=177.029, v2=1218.29, M2=2.13,
    #     gamma=1.131,
    #     M_pressure=0.7*2.13,
    #     impulse=True,
    #     use_oblique_shock_inlet=True, shock_deflection_deg=4.0,
    # )
    res = design_rotor(params)
    plot_blade_geometry(res, show=False)
    plot_flow_field(res, show=False)
    plot_wall_mach(res, show=False)
    plt.show()