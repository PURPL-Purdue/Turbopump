from collections import namedtuple
from dataclasses import dataclass
import math

import numpy as np
from matplotlib.widgets import Slider, Button
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
import tkinter as tk
from tkinter import ttk
from PIL import Image
import io

plt.switch_backend('TkAgg')  # tkinter backend

State = namedtuple("State", "x y th nu mu")

"""
GAS DYNAMICS
"""

def prandtl_meyer(M, gamma=1.4):
    """Prandtl-Meyer angle [rad]."""
    if M < 1.0:
        raise ValueError("M must be >= 1")
    g = (gamma + 1.0) / (gamma - 1.0)
    return (math.sqrt(g) * math.atan(math.sqrt((M * M - 1.0) / g))
            - math.atan(math.sqrt(M * M - 1.0)))


def mass_flux_function(M, gamma=1.4):
    """rho*V / (rho0*a0), proportional to A*/A."""
    return M * (1.0 + 0.5 * (gamma - 1.0) * M * M) ** (-(gamma + 1.0) / (2.0 * (gamma - 1.0)))


class _MachFromNu:
    """Fast inverse Prandtl-Meyer: table interpolation + Newton polish."""

    def __init__(self, gamma, M_lo, M_hi, n=6001):
        self.g = gamma
        self.M_lo = max(1.0, M_lo)
        Mg = np.linspace(self.M_lo, M_hi, n)
        self.Mgrid = Mg
        self.nugrid = np.array([prandtl_meyer(m, gamma) for m in Mg])

    def M(self, nu):
        if nu <= 1e-14:
            return 1.0
        g = self.g
        M = float(np.interp(nu, self.nugrid, self.Mgrid))
        for _ in range(3):
            M = max(M, 1.0 + 1e-12)
            f = prandtl_meyer(M, g) - nu
            dfdM = math.sqrt(M * M - 1.0) / (M * (1.0 + 0.5 * (g - 1.0) * M * M))
            M -= f / dfdM
        return M

    def mu(self, nu):
        return math.asin(1.0 / self.M(nu))


"""
GEOMETRY HELPER: INTERSECTION OF TWO RAYS GIVEN BY ANGLES
"""
def _intersect(x1, y1, a1, x2, y2, a2):
    """Return (s, t) with (x1,y1)+s*(cos a1, sin a1) = (x2,y2)+t*(cos a2, sin a2)."""
    c1, s1 = math.cos(a1), math.sin(a1)
    c2, s2 = math.cos(a2), math.sin(a2)
    det = c2 * s1 - c1 * s2
    if abs(det) < 1e-14:
        raise RuntimeError("Characteristic lines are (nearly) parallel; "
                           "inlet Mach number too close to 1 or grid too coarse.")
    dx, dy = x2 - x1, y2 - y1
    s = (c2 * dy - s2 * dx) / det
    t = (c1 * dy - s1 * dx) / det
    return s, t


"""
Wall: arc phase followed by cancellation phase
"""
class _Wall:
    def __init__(self, sigma, start, center, radius, K_out_e, K_arr_e, mach, tol=1e-10):
        self.sig = sigma # +1 upper wall, -1 lower wall
        self.pts = [start]
        self.center = center
        self.r = radius
        self.K_out_e = K_out_e # exit value of the emitted invariant
        self.K_arr_e = K_arr_e # exit value of the arriving invariant
        self.mach = mach
        self.tol = tol
        self.switched = False
        self.i_switch = None # index of first cancel-phase point
        self.done = False

    def _arc_point(self, A, prev, K_arr):
        """Intersection of the arriving characteristic from A with the circular arc."""
        sig, r = self.sig, self.r
        Cx, Cy = self.center
        for omega in (1.0, 0.5, 0.25): # relaxation, in case of coarse grid
            th_w = prev.th
            ok = False
            for _ in range(200):
                nu_w = max(sig * (th_w - K_arr), 0.0)
                mu_w = self.mach.mu(nu_w)
                a = 0.5 * ((A.th + sig * A.mu) + (th_w + sig * mu_w))
                dx, dy = math.cos(a), math.sin(a)
                bx, by = A.x - Cx, A.y - Cy
                b = dx * bx + dy * by
                disc = b * b - (bx * bx + by * by - r * r)
                if disc < 0.0:
                    return None # ray misses the arc
                s = -b - math.sqrt(disc) # first hit: flow lies outside circle
                Px, Py = A.x + s * dx, A.y + s * dy
                th_geo = math.atan2(sig * (Px - Cx) / r, -sig * (Py - Cy) / r)
                if abs(th_geo - th_w) < 1e-13:
                    ok = True
                    th_w = th_geo
                    break
                th_w += omega * (th_geo - th_w)
            if ok:
                nu_w = max(sig * (th_w - K_arr), 0.0)
                return State(Px, Py, th_w, nu_w, self.mach.mu(nu_w))
        return None

    def advance(self, A):
        """Create the next wall point from node A (arriving characteristic)."""
        sig = self.sig
        prev = self.pts[-1]
        K_arr = A.th - sig * A.nu
        if not self.switched:
            st = self._arc_point(A, prev, K_arr)
            if st is not None:
                K_out = st.th + sig * st.nu
                if sig * (K_out - self.K_out_e) < -self.tol:
                    self.pts.append(st)
                    return st
            self.switched = True
            self.i_switch = len(self.pts)
        # cancellation phase: wall angle fixed algebraically
        th_w = 0.5 * (self.K_out_e + K_arr)
        nu_w = sig * (th_w - K_arr)
        mu_w = self.mach.mu(nu_w)
        aC = 0.5 * ((A.th + sig * A.mu) + (th_w + sig * mu_w))
        aW = 0.5 * (prev.th + th_w)
        s, t = _intersect(A.x, A.y, aC, prev.x, prev.y, aW)
        if s <= 0.0 or t <= 0.0:
            raise RuntimeError(
                "Wall point falls upstream of the previous wall point "
                "(increase n_data, or the arc radius is too large/small for "
                "this geometry).")
        st = State(A.x + s * math.cos(aC), A.y + s * math.sin(aC), th_w, nu_w, mu_w)
        self.pts.append(st)
        if -sig * (K_arr - self.K_arr_e) >= -self.tol:
            self.done = True
        return st


"""
Result container
"""
@dataclass
class NozzleResult:
    upper: np.ndarray # (n,2) upper wall, starts at inlet
    lower: np.ndarray # (n,2) lower wall
    upper_theta: np.ndarray # wall angle [deg]
    lower_theta: np.ndarray
    upper_mach: np.ndarray # wall Mach number
    lower_mach: np.ndarray
    i_switch_upper: int # index where arc ends / cancellation begins
    i_switch_lower: int
    inlet_line: np.ndarray # (2,2) lower->upper
    exit_line: np.ndarray # (2,2) lower->upper
    nodes: dict # (p,q) -> State
    lines_plus: list # list of (n,2) polylines (C+)
    lines_minus: list # list of (n,2) polylines (C-)
    info: dict
    upper_with_extension: np.ndarray # (n,2) upper wall, starts at inlet, extended x of lower wall


"""
SOLVER
"""
def design_nozzle(h_i, M_i, theta_i_deg, M_e, theta_e_deg, r_i,
                  gamma=1.4, n_data=40, inlet_center=(0.0, 0.0),
                  max_levels=200000):

    if not (M_i > 1.0):
        raise ValueError("M_i must be > 1 (sonic inlet makes the first characteristics "
                         "parallel to the inlet line; start at e.g. M_i = 1.05).")
    if M_e <= M_i:
        raise ValueError("M_e must exceed M_i for an expansion-only design.")
    if h_i <= 0 or r_i <= 0:
        raise ValueError("h_i and r_i must be > 0")
    if n_data < 4:
        raise ValueError("n_data must be >= 4")

    th_i = math.radians(theta_i_deg)
    th_e = math.radians(theta_e_deg)
    nu_i = prandtl_meyer(M_i, gamma)
    nu_e = prandtl_meyer(M_e, gamma)

    Km_i, Kp_i = th_i + nu_i, th_i - nu_i
    Km_e, Kp_e = th_e + nu_e, th_e - nu_e

    if Km_e < Km_i - 1e-12 or Kp_e > Kp_i + 1e-12:
        raise ValueError(
            "Infeasible: an expansion-only passage needs |theta_e - theta_i| <= "
            f"nu_e - nu_i.  Here |dtheta| = {abs(theta_e_deg - theta_i_deg):.3f} deg, "
            f"d(nu) = {math.degrees(nu_e - nu_i):.3f} deg.")

    mach = _MachFromNu(gamma, M_i * 0.999, M_e * 1.01)

    # inlet line and arcs
    tvec = np.array([math.cos(th_i), math.sin(th_i)])
    nvec = np.array([-math.sin(th_i), math.cos(th_i)])
    c0 = np.array(inlet_center, float)
    L0 = c0 - 0.5 * h_i * nvec
    U0 = c0 + 0.5 * h_i * nvec

    M = n_data + 1
    mu_i = mach.mu(nu_i)
    data = []
    for j in range(M):
        P = L0 + (U0 - L0) * j / (M - 1)
        data.append(State(P[0], P[1], th_i, nu_i, mu_i))

    upper = _Wall(+1, data[M - 1], tuple(U0 + r_i * nvec), r_i, Km_e, Kp_e, mach)
    lower = _Wall(-1, data[0], tuple(L0 - r_i * nvec), r_i, Kp_e, Km_e, mach)
    Wu, Wl = upper.pts, lower.pts

    def emit_plus(p):
        if p <= M - 1:
            return data[M - 1 - p]
        i = p - M + 1
        return Wl[i] if i < len(Wl) else None

    def emit_minus(q):
        if q <= M - 1:
            return data[q]
        i = q - M + 1
        return Wu[i] if i < len(Wu) else None

    nodes = {}
    p_exit = q_exit = None

    def interior(pP, pM, key):
        Kp = pP.th - pP.nu
        Km = pM.th + pM.nu
        th = 0.5 * (Km + Kp)
        nu = 0.5 * (Km - Kp)
        mu = mach.mu(nu)
        aP = 0.5 * ((pP.th + pP.mu) + (th + mu))
        aM = 0.5 * ((pM.th - pM.mu) + (th - mu))
        s, t = _intersect(pP.x, pP.y, aP, pM.x, pM.y, aM)
        if s <= 0.0 or t <= 0.0:
            raise RuntimeError(f"Node {key}: characteristics do not converge downstream "
                               "(coarse grid / unsuitable r_i, h_i).")
        return State(pP.x + s * math.cos(aP), pP.y + s * math.sin(aP), th, nu, mu)

    #  march in levels s = p + q 
    s_lvl = M
    while True:
        both = p_exit is not None and q_exit is not None
        if both and s_lvl > 2 * max(p_exit, q_exit) + M - 2:
            break
        if s_lvl > max_levels:
            raise RuntimeError("No convergence to the exit state: check that the inputs are "
                               "consistent (try larger r_i or n_data).")
        p_lo = max(1, -(-(s_lvl - M + 2) // 2))
        p_hi = (s_lvl + M - 2) // 2
        for p in range(p_lo, p_hi + 1):
            q = s_lvl - p
            if q < 1:
                continue
            qmin = max(M - p, p - M + 2)
            pmin = max(M - q, q - M + 2)
            if not (qmin <= q <= p + M - 2):
                continue
            # prune nodes that no wall point depends on
            if p_exit is not None and q_exit is not None and p > p_exit and q > q_exit:
                continue
            pP = nodes.get((p, q - 1)) if q > qmin else emit_plus(p)
            pM = nodes.get((p - 1, q)) if p > pmin else emit_minus(q)
            if pP is None or pM is None:
                continue # line does not exist (wall already ended)
            A = interior(pP, pM, (p, q))
            nodes[(p, q)] = A
            if q == p + M - 2 and not upper.done and len(Wu) == p:
                upper.advance(A)
                if upper.done:
                    p_exit = p
            if p == q + M - 2 and not lower.done and len(Wl) == q:
                lower.advance(A)
                if lower.done:
                    q_exit = q
        s_lvl += 1

    #  assemble output 
    Wu_arr = np.array([[w.x, w.y] for w in Wu])
    Wl_arr = np.array([[w.x, w.y] for w in Wl])
    exit_line = np.array([Wl_arr[-1], Wu_arr[-1]])

    # downstream side of the exit line -> excluded from the plotted net
    cvec = exit_line[1] - exit_line[0]
    nrm = np.array([cvec[1], -cvec[0]])
    nrm /= np.linalg.norm(nrm)
    if nrm @ np.array([math.cos(th_e), math.sin(th_e)]) < 0:
        nrm = -nrm

    def inside(st):
        return (st.x - exit_line[0, 0]) * nrm[0] + (st.y - exit_line[0, 1]) * nrm[1] <= 1e-9

    def poly(start, keys, end):
        pts = [start] + [nodes[k] for k in keys if k in nodes] + ([end] if end is not None else [])
        pts = [s for s in pts if inside(s)]
        return np.array([[s.x, s.y] for s in pts])

    lines_plus, lines_minus = [], []
    for p in range(1, len(Wu)):
        st = emit_plus(p)
        if st is None:
            continue
        qmin, qmax = max(M - p, p - M + 2), p + M - 2
        lines_plus.append(poly(st, [(p, q) for q in range(qmin, qmax + 1)], Wu[p]))
    for q in range(1, len(Wl)):
        st = emit_minus(q)
        if st is None:
            continue
        pmin, pmax = max(M - q, q - M + 2), q + M - 2
        lines_minus.append(poly(st, [(p, q) for p in range(pmin, pmax + 1)], Wl[q]))

    #  mass-conservation diagnostic 
    width_exit = abs(cvec[0] * math.sin(th_e) - cvec[1] * math.cos(th_e))
    width_expected = h_i * mass_flux_function(M_i, gamma) / mass_flux_function(M_e, gamma)
    info = dict(
        nu_i_deg=math.degrees(nu_i), nu_e_deg=math.degrees(nu_e),
        theta_upper_max_deg=math.degrees(0.5 * (Km_e + Kp_i)),
        theta_lower_min_deg=math.degrees(0.5 * (Kp_e + Km_i)),
        exit_width=width_exit, exit_width_isentropic=width_expected,
        mass_balance_error=(width_exit - width_expected) / width_expected,
        n_arc_points_upper=upper.i_switch, n_arc_points_lower=lower.i_switch,
        length=float(max(Wu_arr[-1, 0], Wl_arr[-1, 0]) - min(Wu_arr[0, 0], Wl_arr[0, 0])),
    )
    turn_u = math.degrees(0.5 * (Km_e - Km_i))     # net turning of each wall
    turn_l = math.degrees(0.5 * (Kp_i - Kp_e))
    coarse = [n for n, isw, turn in (("upper", upper.i_switch, turn_u),
                                     ("lower", lower.i_switch, turn_l))
              if turn > 1.0 and isw < 5]
    if coarse:
        info["warning"] = (f"Fewer than 5 grid points on the {'/'.join(coarse)} arc: "
                           "under-resolved; increase n_data or r_i.")

    # add extension of top surface tangent up to same x as bottom wall last point
    Wu_extended = Wu_arr.copy()
    if len(Wu) > 1 and len(Wl) > 1:
        th = Wu[-1].x - Wu[-2].x
        dy = Wu[-1].y - Wu[-2].y
        if abs(th) > 1e-12:
            slope = dy / th
            x_ext = Wl[-1].x
            y_ext = Wu[-1].y + slope * (x_ext - Wu[-1].x)
            Wu_extended = np.vstack((Wu_arr, [x_ext, y_ext]))

    return NozzleResult(
        upper=Wu_arr, lower=Wl_arr,
        upper_theta=np.degrees([w.th for w in Wu]), lower_theta=np.degrees([w.th for w in Wl]),
        upper_mach=np.array([mach.M(w.nu) for w in Wu]),
        lower_mach=np.array([mach.M(w.nu) for w in Wl]),
        i_switch_upper=upper.i_switch, i_switch_lower=lower.i_switch,
        inlet_line=np.array([[L0[0], L0[1]], [U0[0], U0[1]]]),
        exit_line=exit_line, nodes=nodes,
        lines_plus=lines_plus, lines_minus=lines_minus, info=info,
        upper_with_extension=Wu_extended
    )


"""
PLOT/REPORT
"""
def plot_nozzle(res, show_net=True, title=None,
                PLOT_AT_ONCE=False, PLOT_WINDOW=None, RETURN_IMAGE=False, NO_VIS=False):
    fig, ax = plt.subplots(figsize=(12, 6))
    if show_net:
        for ln in res.lines_plus:
            if len(ln) > 1:
                ax.plot(ln[:, 0], ln[:, 1], color="tab:red", lw=0.35, alpha=0.6)
                # ax.scatter(ln[:, 0], ln[:, 1])
        for ln in res.lines_minus:
            if len(ln) > 1:
                ax.plot(ln[:, 0], ln[:, 1], color="tab:blue", lw=0.35, alpha=0.6)
                # ax.scatter(ln[:, 0], ln[:, 1])
    for W, isw, lab in ((res.upper, res.i_switch_upper, "upper"),
                        (res.lower, res.i_switch_lower, "lower")):
        ax.plot(W[:, 0], W[:, 1], "k", lw=2.2, label=f"{lab} wall")
        ax.plot(W[:isw + 1, 0], W[:isw + 1, 1], color="tab:green", lw=3.5)
        ax.plot(*W[isw], "o", color="tab:orange", ms=6, zorder=6)

    # draw extension of top surface tangent up to same x as bottom wall last point
    if len(res.upper) > 1 and len(res.lower) > 1:
        th = res.upper[-1, 0] - res.upper[-2, 0]
        dy = res.upper[-1, 1] - res.upper[-2, 1]
        if abs(th) > 1e-12:
            slope = dy / th
            x_ext = res.lower[-1, 0]
            y_ext = res.upper[-1, 1] + slope * (x_ext - res.upper[-1, 0])
            ax.plot([res.upper[-1, 0], x_ext], [res.upper[-1, 1], y_ext],
                    "k", lw=2.5, ls="--", label="wall tangent extension")

    ax.plot(res.inlet_line[:, 0], res.inlet_line[:, 1], "g--", lw=1.2, label="inlet line")
    ax.plot(res.exit_line[:, 0], res.exit_line[:, 1], "m--", lw=1.2, label="exit line")
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel("x"); ax.set_ylabel("y")
    ax.set_title(title or "MOC passage design") # (green = circular arcs, orange = arc -> cancellation)
    ax.grid(alpha=0.25); ax.legend(loc="best")
    plt.tight_layout()
    # return fig, ax

    img = None
    
    if RETURN_IMAGE:
        buf = io.BytesIO()
        fig.savefig(buf, format='png', bbox_inches='tight')
        buf.seek(0)

        img = Image.open(buf)
        # buf.close()
    
    if not NO_VIS:
        if not PLOT_AT_ONCE:
            plt.show()
        else:
            PLOT_WINDOW.addPlot("Nozzle MOC Contour", plt.gcf())
    else:
        plt.close(fig)

    if RETURN_IMAGE:
        return img

def create_geometry(res):
    upper_profile = np.column_stack((res.upper[:, 0], res.upper[:, 1]))
    lower_profile = np.column_stack((res.lower[:, 0], res.lower[:, 1]))
    # append tangent extension to upper wall
    if len(res.upper) > 1 and len(res.lower) > 1:
        if (res.upper[-1, 0] < res.lower[-1, 0]):
            dx = res.upper[-1, 0] - res.upper[-2, 0]
            dy = res.upper[-1, 1] - res.upper[-2, 1]
            if abs(dx) > 1e-12:
                slope = dy / dx
                x_ext = res.lower[-1, 0]
                y_ext = res.upper[-1, 1] + slope * (x_ext - res.upper[-1, 0])
                upper_profile = np.vstack((upper_profile, [x_ext, y_ext]))
    geometry = {
        "upper_wall": upper_profile,
        "lower_wall": lower_profile,
        "inlet_line": res.inlet_line,
    }
    return geometry

def print_report(res):
    i = res.info
    print(f"nu_i = {i['nu_i_deg']:.4f} deg, nu_e = {i['nu_e_deg']:.4f} deg")
    print(f"peak upper-wall angle = {i['theta_upper_max_deg']:.4f} deg,"
          f" min lower-wall angle = {i['theta_lower_min_deg']:.4f} deg")
    print(f"upper wall: {len(res.upper)} pts ({i['n_arc_points_upper']} on arc); "
          f"lower wall: {len(res.lower)} pts ({i['n_arc_points_lower']} on arc)")
    print(f"exit width normal to flow = {i['exit_width']:.6f}  "
          f"(isentropic mass balance: {i['exit_width_isentropic']:.6f}, "
          f"error {100*i['mass_balance_error']:+.4f} %)")
    print(f"axial length = {i['length']:.4f}")
    if "warning" in i:
        print("WARNING:", i["warning"])