from dataclasses import dataclass
import math
import numpy as np
import matplotlib.pyplot as plt

from .moc_solver import design_nozzle

def bezier(P0, P1, P2, P3, n=80):
    """Cubic Bezier curve, n points."""
    t = np.linspace(0.0, 1.0, n)[:, None]
    return ((1 - t) ** 3 * P0 + 3 * (1 - t) ** 2 * t * P1
            + 3 * (1 - t) * t ** 2 * P2 + t ** 3 * P3)

def quadratic_bezier(P0, P1, P2, n=80):
    """Quadratic Bezier curve, n points."""
    t = np.linspace(0.0, 1.0, n)[:, None]
    return ((1 - t) ** 2 * P0 + 2 * (1 - t) * t * P1 + t ** 2 * P2)


def extend_to_x(W, theta_deg, x_target, n_points=10):
    """Extend a wall along its final tangent (angle theta) to x = x_target."""
    if W[-1, 0] >= x_target - 1e-12:
        return W
    # dx = x_target - W[-1, 0]
    # tip = W[-1] + np.array([dx, dx * math.tan(math.radians(theta_deg))])
    dx_list = np.linspace(0.0, x_target - W[-1, 0], n_points + 1)[1:]
    dy_list = dx_list * math.tan(math.radians(theta_deg))
    tip = W[-1] + np.column_stack([dx_list, dy_list])
    return np.vstack([W, tip])


def _resample(poly, n):
    d = np.r_[0.0, np.cumsum(np.hypot(*np.diff(poly, axis=0).T))]
    u = np.linspace(0.0, d[-1], n)
    return np.column_stack([np.interp(u, d, poly[:, 0]), np.interp(u, d, poly[:, 1])])


def _seg_cross(A, B):
    """Boolean matrix: does segment i of polyline A cross segment j of polyline B?"""
    p = A[:-1, None, :]
    r = (A[1:] - A[:-1])[:, None, :]
    q = B[None, :-1, :]
    s = (B[1:] - B[:-1])[None, :, :]

    def cross(u, v):
        return u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]

    rxs = cross(r, s)
    qp = q - p
    with np.errstate(divide="ignore", invalid="ignore"):
        t = cross(qp, s) / rxs
        u = cross(qp, r) / rxs
    return (np.abs(rxs) > 1e-14) & (t >= 0) & (t <= 1) & (u >= 0) & (u <= 1)


def _self_intersects(closed, n=700):
    P = _resample(closed, n)
    X = _seg_cross(P, P)
    m = len(P) - 1
    i, j = np.indices(X.shape)
    dist = np.abs(i - j)
    dist = np.minimum(dist, m - dist) # wrap-around neighbours
    return bool(np.any(X & (dist > 1)))


def _min_gap(A, B, n=1500):
    A, B = _resample(A, n), _resample(B, n)
    d2 = ((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)
    return float(np.sqrt(d2.min()))

def _refine_wall(W, n_data, x_refine_start):
    """Refine the wall points near the outlet (x > x_refine_start)."""
    if W[-1, 0] <= x_refine_start:
        return W
    idx = np.searchsorted(W[:, 0], x_refine_start)
    W1 = W[:idx]
    W2 = W[idx:]
    d = np.r_[0.0, np.cumsum(np.hypot(*np.diff(W2, axis=0).T))]
    u = np.linspace(0.0, d[-1], n_data)
    W2_resampled = np.column_stack([np.interp(u, d, W2[:, 0]), np.interp(u, d, W2[:, 1])])
    return np.vstack([W1, W2_resampled])



@dataclass
class StatorResult:
    outline: np.ndarray # closed blade outline (n,2), blade 0
    suction: np.ndarray # LE-Bezier + suction wall (n,2)
    pressure: np.ndarray # LE-Bezier + pressure wall, LE -> TE order (n,2)
    le_arc: np.ndarray # leading-edge circle arc (n,2)
    le_center: np.ndarray
    r_le: float
    pitch_vec: np.ndarray
    nozzle: object # NozzleResult from design_nozzle
    info: dict

def design_stator(h_i, M_i, theta_i_deg, M_e, theta_e_deg, r_i,
                  r_le, s, N, gamma=1.4, n_data=40,
                  pitch_angle_deg=90.0, le_dist=None, bez_tension=0.4,
                  n_bez=80, n_arc=60, inlet_center=(0.0, 0.0)):
    """
    h_i, M_i, theta_i_deg, M_e, theta_e_deg, r_i, gamma, n_data
    as for design_nozzle (h_i = throat/inlet-line height)
    r_le leading-edge circle radius
    s blade pitch (spacing along the cascade front)
    N number of blades in the full wheel (used for the cascade count and the implied 
    mean radius  r_m = N*s/(2*pi))
    pitch_angle_deg  direction of the pitch vector (90 = +y, axial = +x)
    le_dist axial-ish distance (along inlet flow direction) from the
    upstream-most wall start to the LE-circle centre.  None = auto.
    bez_tension Bezier handle length as a fraction of the LE->wall distance
    """
    if r_le <= 0 or s <= 0:
        raise ValueError("r_le and s must be > 0")
    if N < 1:
        raise ValueError("N must be >= 1")

    res = design_nozzle(h_i=h_i, M_i=M_i, theta_i_deg=theta_i_deg, M_e=M_e,
                        theta_e_deg=theta_e_deg, r_i=r_i, gamma=gamma,
                        n_data=n_data, inlet_center=inlet_center)

    th = math.radians(theta_i_deg)
    t_hat = np.array([math.cos(th), math.sin(th)])
    n_hat = np.array([-math.sin(th), math.cos(th)])
    al = math.radians(pitch_angle_deg)
    g = s * np.array([math.cos(al), math.sin(al)])

    # blade-0 surfaces from the nozzle walls 
    suc = res.lower.copy() # suction  = lower wall
    prs = res.upper - g # pressure = upper wall shifted down one pitch

    # refine stator upper and lower wall near the outlet as expnsion waves 
    # are farther apart so grid is not as dense
    x_refine_suc_start = 0.75 * suc[-1, 0] + 0.25 * suc[0, 0]
    x_refine_prs_start = 0.75 * prs[-1, 0] + 0.25 * prs[0, 0]
    suc = _refine_wall(suc, n_data, x_refine_start=x_refine_suc_start)
    prs = _refine_wall(prs, n_data, x_refine_start=x_refine_suc_start)

    # trailing edge: extend the shorter wall to a common axial plane 
    x_te = max(suc[-1, 0], prs[-1, 0])
    suc = extend_to_x(suc, res.lower_theta[-1], x_te)
    prs = extend_to_x(prs, res.upper_theta[-1], x_te)
    te_thickness = float(suc[-1, 1] - prs[-1, 1])
    if te_thickness <= 0:
        raise ValueError(
            f"Trailing edge has non-positive thickness ({te_thickness:.3f}): the pitch s "
            "is too small for the requested exit state (passage is wider than the pitch).")

    # leading edge
    L0, P0 = suc[0], prs[0]
    d = P0 - L0
    aP, bP = float(d @ t_hat), float(d @ n_hat) # P0 in the (t, n) frame of L0
    T = -bP # blade thickness normal to inlet flow
    if T <= 0:
        raise ValueError(f"Blade thickness at the throat is non-positive ({T:.3f}): "
                         "pitch s is too small (need s*cos(theta_i) > h_i for axial cascade).")
    warnings = []
    if 2 * r_le > T:
        warnings.append(f"LE diameter {2*r_le:.3f} exceeds blade thickness {T:.3f} at the "
                        "throat start; the LE will look bulbous.")

    if le_dist is None:
        le_dist = max(3.0 * r_le, T - 2.0 * r_le)
    a_c = min(aP, 0.0) - le_dist
    b_c = 0.5 * bP # centred between the two surfaces
    C = L0 + a_c * t_hat + b_c * n_hat

    S0 = C + r_le * n_hat # suction-side tangent point
    Pt = C - r_le * n_hat # pressure-side tangent point
    dS, dP = -a_c, aP - a_c # handle base lengths (along t)
    k = bez_tension

    bez_s = bezier(S0, S0 + k * dS * t_hat, L0 - k * dS * t_hat, L0, n_bez)
    bez_p = bezier(P0, P0 - k * dP * t_hat, Pt + k * dP * t_hat, Pt, n_bez) # P0 -> Pt

    phi = th - 0.5 * math.pi - np.linspace(0.0, math.pi, n_arc) # Pt -> front -> S0
    arc = C + r_le * np.column_stack([np.cos(phi), np.sin(phi)])

    # assemble 
    suction = np.vstack([bez_s, suc[1:]]) # LE -> TE
    pressure = np.vstack([bez_p[::-1], prs[1:]]) # LE -> TE
    outline = np.vstack([bez_s, suc[1:], prs[::-1], bez_p[1:], arc[1:-1]])
    outline = np.vstack([outline, outline[0]]) # close

    # validity checks
    if _self_intersects(outline):
        raise ValueError("Blade outline self-intersects; adjust s, r_le, le_dist or r_i.")
    if bool(np.any(_seg_cross(_resample(outline, 700), _resample(outline + g, 700)))):
        raise ValueError("Adjacent blades overlap; increase the pitch s.")
    gap = _min_gap(outline, outline + g)
    if gap < 0.95 * h_i:
        warnings.append(f"Minimum blade-to-blade gap {gap:.3f} is smaller than h_i = {h_i:.3f} "
                        "(passage narrows upstream of the throat).")

    x_le = float(outline[:, 0].min())
    info = dict(
        pitch=s, N=N, mean_radius=N * s / (2 * math.pi),
        throat_h=h_i, min_gap=gap,
        blade_thickness_at_throat=T, te_thickness_axial_plane=te_thickness,
        le_center=tuple(C), le_dist=le_dist,
        axial_chord=float(x_te - x_le),
        solidity_axial=float((x_te - x_le) / s),
        nozzle=res.info, warnings=warnings,
    )
    return StatorResult(outline=outline, suction=suction, pressure=pressure,
                        le_arc=arc, le_center=C, r_le=r_le, pitch_vec=g,
                        nozzle=res, info=info)

def design_quadratic_stator(h_i, M_i, theta_i_deg, M_e, theta_e_deg, r_i,
                  r_le, s, N, gamma=1.4, n_data=40,
                  pitch_angle_deg=90.0, le_dist=None, half_angle=50,
                  n_bez=80, n_arc=60, inlet_center=(0.0, 0.0),
                  r_te=None, n_te_arc=61, extend_for_te=False):
    """
    h_i, M_i, theta_i_deg, M_e, theta_e_deg, r_i, gamma, n_data
    as for design_nozzle (h_i = throat/inlet-line height)
    r_le leading-edge circle radius
    s blade pitch (spacing along the cascade front)
    N number of blades -> i get pitch
    pitch_angle_deg  direction of the pitch vector (90 = +y, axial = +x)
    le_dist axial-ish distance (along inlet flow direction) from the
    upstream-most throat start to the LE-circle centre;  None = auto (grown until
    the Bezier control points are valid)
    half_angle: angular position (deg, 0 < half_angle < 90) of the two tangent points on
    the LE circle, measured from the stagnation point (front of the circle) towards the
    suction / pressure side. The tangent lines there are tilted (90 - half_angle) deg
    from the inlet flow direction and are intersected with the MOC wall tangent lines
    at the throat start to give the quadratic Bezier control points.
    r_te: trailing-edge circle radius; if none i use the circle tangent to both wall end
    tangents whose rearmost point lies on the original exit plane (x_te)
    n_te_arc: points on the trailing-edge arc (forced odd so the midpoint is a node)
    """
    if r_le <= 0 or s <= 0:
        raise ValueError("r_le and s must be > 0")
    if N < 1:
        raise ValueError("N must be >= 1")
    if not (0.0 < half_angle < 90.0):
        raise ValueError("half_angle must be strictly between 0 and 90 degrees")
    if r_te is not None and r_te <= 0:
        raise ValueError("r_te must be > 0")

    res = design_nozzle(h_i=h_i, M_i=M_i, theta_i_deg=theta_i_deg, M_e=M_e,
                        theta_e_deg=theta_e_deg, r_i=r_i, gamma=gamma,
                        n_data=n_data, inlet_center=inlet_center)

    th = math.radians(theta_i_deg)
    t_hat = np.array([math.cos(th), math.sin(th)])
    n_hat = np.array([-math.sin(th), math.cos(th)])
    al = math.radians(pitch_angle_deg)
    g = s * np.array([math.cos(al), math.sin(al)])
    a = math.radians(half_angle)

    def _unit(theta_deg):
        r = math.radians(theta_deg)
        return np.array([math.cos(r), math.sin(r)])

    # blade-0 surfaces from the nozzle walls
    suc = res.lower.copy() # suction  = lower wall
    prs = res.upper - g # pressure = upper wall shifted down one pitch

    # refine stator upper and lower wall near the outlet as expansion waves
    # are farther apart so grid is not as dense
    x_refine_suc_start = 0.75 * suc[-1, 0] + 0.25 * suc[0, 0]
    x_refine_prs_start = 0.75 * prs[-1, 0] + 0.25 * prs[0, 0]
    suc = _refine_wall(suc, n_data, x_refine_start=x_refine_suc_start)
    prs = _refine_wall(prs, n_data, x_refine_start=x_refine_suc_start)

    # wall tangent directions at throat start (LE side) and at the exit (TE side)
    w_s0, w_p0 = _unit(res.lower_theta[0]), _unit(res.upper_theta[0])
    w_s1, w_p1 = _unit(res.lower_theta[-1]), _unit(res.upper_theta[-1])

    
    # trailing-edge circle, tangent to the end tangent lines of both walls
    E_s, E_p = suc[-1], prs[-1]
    x_te = max(E_s[0], E_p[0])
    n_s = np.array([-w_s1[1], w_s1[0]]) # "upward" normals of the end tangent lines
    n_p = np.array([-w_p1[1], w_p1[0]])
    try:
        if r_te is None:
            # unknowns (cx, cy, r):  n_s.(c-E_s) = -r,  n_p.(c-E_p) = +r,  cx + r = x_te
            A = np.array([[n_s[0], n_s[1], 1.0],
                          [n_p[0], n_p[1], -1.0],
                          [1.0, 0.0, 1.0]])
            rhs = np.array([n_s @ E_s, n_p @ E_p, x_te])
            cx, cy, r_t = np.linalg.solve(A, rhs)
        else:
            A = np.array([[n_s[0], n_s[1]], [n_p[0], n_p[1]]])
            rhs = np.array([n_s @ E_s - r_te, n_p @ E_p + r_te])
            cx, cy = np.linalg.solve(A, rhs)
            r_t = r_te
    except np.linalg.LinAlgError:
        raise ValueError("Cannot fit the trailing-edge circle: the wall end tangents are "
                         "(nearly) parallel for the requested r_te.")
    r_t = float(r_t)
    if r_t <= 0:
        raise ValueError(f"Trailing-edge circle radius is non-positive ({r_t:.3f}): the pitch s "
                         "is too small for the requested exit state (passage is wider than the pitch).")
    C_te = np.array([cx, cy])
    T_s = C_te + r_t * n_s  # tangent point on suction wall
    T_p = C_te - r_t * n_p  # tangent point on pressure wall

    def _end_at(W, T, d, n_ext=8):
        """Cut the wall at the tangent point T (or extend along its tangent d up to T)."""
        keep = W[(W - T) @ d < -1e-12]
        if len(keep) < 2:
            raise ValueError("Trailing-edge circle swallows the wall; reduce r_te.")
        f = np.linspace(0.0, 1.0, n_ext + 1)[1:, None]
        return np.vstack([keep, keep[-1] + f * (T - keep[-1])])

    suc = _end_at(suc, T_s, w_s1)
    prs = _end_at(prs, T_p, w_p1)

    # arc from the suction tangent point, round the rear, to the pressure tangent point
    a_s = math.atan2(n_s[1], n_s[0])
    a_p = math.atan2(-n_p[1], -n_p[0])
    while a_p > a_s:
        a_p -= 2.0 * math.pi
    if n_te_arc % 2 == 0:
        n_te_arc += 1
    ang = np.linspace(a_s, a_p, n_te_arc)
    te_arc = C_te + r_t * np.column_stack([np.cos(ang), np.sin(ang)])
    m_mid = (n_te_arc - 1) // 2

    # leading edge: circle + two quadratic Beziers    
    L0, P0 = suc[0], prs[0]
    d = P0 - L0
    aP, bP = float(d @ t_hat), float(d @ n_hat)  # P0 in the (t, n) frame of L0
    T = -bP  # blade thickness normal to inlet flow
    if T <= 0:
        raise ValueError(f"Blade thickness at the throat is non-positive ({T:.3f}): "
                         "pitch s is too small (need s*cos(theta_i) > h_i for axial cascade).")
    warnings = []
    if 2 * r_le > T:
        warnings.append(f"LE diameter {2*r_le:.3f} exceeds blade thickness {T:.3f} at the "
                        "throat start; the LE will look bulbous.")

    def _le_geometry(ld):
        """LE circle centre, tangent points and Bezier control points; None if invalid."""
        a_c = min(aP, 0.0) - ld
        C = L0 + a_c * t_hat + 0.5 * bP * n_hat  # centred between the two surfaces
        found = []
        for sign, W0, w in ((-1.0, L0, w_s0), (+1.0, P0, w_p0)):
            phi = th + math.pi + sign * a  # suction side: front - a, pressure side: front + a
            u = np.array([math.cos(phi), math.sin(phi)])
            Q = C + r_le * u  # tangent point on the circle
            dt = np.array([-u[1], u[0]])
            if dt @ t_hat < 0:  # tangent direction pointing downstream
                dt = -dt
            M = np.column_stack([dt, -w])
            if abs(np.linalg.det(M)) < 1e-9:
                return None
            lam, mu = np.linalg.solve(M, W0 - Q)  # Q + lam*dt = W0 + mu*w
            if lam <= 0.0 or mu >= 0.0:
                return None
            found.append((Q, Q + lam * dt))
        return C, found[0], found[1]

    if le_dist is None:
        ld = max(3.0 * r_le, T - 2.0 * r_le)
        geo = None
        for _ in range(40):
            geo = _le_geometry(ld)
            if geo is not None:
                break
            ld *= 1.25
        le_dist = ld
    else:
        geo = _le_geometry(le_dist)
    if geo is None:
        raise ValueError("Could not place the quadratic LE control points: the circle tangent "
                         "lines do not meet the wall tangent lines upstream of the throat. "
                         "Reduce r_le (need r_le*sin(half_angle) < T/2), change half_angle, "
                         "or increase le_dist.")
        
    C, (S_a, Q_s), (P_a, Q_p) = geo

    bez_s = quadratic_bezier(S_a, Q_s, L0, n_bez)  # S_a -> L0
    bez_p = quadratic_bezier(P0, Q_p, P_a, n_bez)  # P0  -> P_a

    phi = th + math.pi + a - np.linspace(0.0, 2.0 * a, n_arc)  # P_a -> front -> S_a
    arc = C + r_le * np.column_stack([np.cos(phi), np.sin(phi)])

    
    # assemble (TE arc split at its midpoint between the two surfaces)
    suction = np.vstack([bez_s, suc[1:], te_arc[1:m_mid + 1]])                  # LE -> TE
    pressure = np.vstack([bez_p[::-1], prs[1:], te_arc[m_mid:-1][::-1]])        # LE -> TE
    outline = np.vstack([bez_s, suc[1:], te_arc[1:-1], prs[::-1], bez_p[1:], arc[1:-1]])
    outline = np.vstack([outline, outline[0]])  # close

    # validity checks
    if _self_intersects(outline):
        raise ValueError("Blade outline self-intersects; adjust s, r_le, half_angle, le_dist, r_te or r_i.")
    if bool(np.any(_seg_cross(_resample(outline, 700), _resample(outline + g, 700)))):
        raise ValueError("Adjacent blades overlap; increase the pitch s.")
    gap = _min_gap(outline, outline + g)
    if gap < 0.95 * h_i:
        warnings.append(f"Minimum blade-to-blade gap {gap:.3f} is smaller than h_i = {h_i:.3f} "
                        "(passage narrows upstream of the throat).")

    x_le = float(outline[:, 0].min())
    x_te_out = float(outline[:, 0].max())
    info = dict(
        pitch=s, N=N, mean_radius=N * s / (2 * math.pi),
        throat_h=h_i, min_gap=gap,
        blade_thickness_at_throat=T, te_thickness_axial_plane=2.0 * r_t,
        te_radius=r_t, te_center=tuple(C_te),
        le_center=tuple(C), le_dist=le_dist,
        le_control_suction=tuple(Q_s), le_control_pressure=tuple(Q_p),
        axial_chord=x_te_out - x_le,
        solidity_axial=(x_te_out - x_le) / s,
        nozzle=res.info, warnings=warnings,
    )
    return StatorResult(outline=outline, suction=suction, pressure=pressure,
                        le_arc=arc, le_center=C, r_le=r_le, pitch_vec=g,
                        nozzle=res, info=info)


def get_stator_upper_lower(st):
    le_arc = st.le_arc

    le_arc_x_min = le_arc[:, 0].min()
    le_arc_x_min_idx = np.argmin(le_arc[:, 0])

    x_lower = np.flipud(le_arc[:le_arc_x_min_idx, 0])
    y_lower = np.flipud(le_arc[:le_arc_x_min_idx, 1])
    x_upper = le_arc[le_arc_x_min_idx:, 0]
    y_upper = le_arc[le_arc_x_min_idx:, 1]

    x_lower = np.concatenate([x_lower, st.pressure[:, 0]])
    y_lower = np.concatenate([y_lower, st.pressure[:, 1]])
    x_upper = np.concatenate([x_upper, st.suction[:, 0]])
    y_upper = np.concatenate([y_upper, st.suction[:, 1]])

    x_upper_end = st.suction[-1, 0]
    y_upper_end = st.suction[-1, 1]
    x_lower_end = st.pressure[-1, 0]
    y_lower_end = st.pressure[-1, 1]

    n_inter_points = 10
    x_te = np.linspace(x_lower_end, x_upper_end, n_inter_points)
    y_te = np.linspace(y_lower_end, y_upper_end, n_inter_points)

    x_lower = np.concatenate([x_lower, x_te])
    y_lower = np.concatenate([y_lower, y_te])

    return x_upper, y_upper, x_lower, y_lower

def plot_cascade(st, show_net=False, title=None):
    N = st.info["N"]
    ks = [-1, 0, 1] if N >= 3 else list(range(N))
    g = st.pitch_vec
    fig, ax = plt.subplots(figsize=(12, 9))

    for k in ks:
        sh = k * g
        ax.fill(st.outline[:, 0] + sh[0], st.outline[:, 1] + sh[1],
                color="0.85", ec="none", zorder=1)
        ax.plot(st.suction[:, 0] + sh[0], st.suction[:, 1] + sh[1], color="tab:blue", lw=2,
                label="suction surface" if k == ks[0] else None, zorder=3)
        ax.plot(st.pressure[:, 0] + sh[0], st.pressure[:, 1] + sh[1], color="tab:red", lw=2,
                label="pressure surface" if k == ks[0] else None, zorder=3)
        ax.plot(st.le_arc[:, 0] + sh[0], st.le_arc[:, 1] + sh[1], "k", lw=2,
                label="leading edge" if k == ks[0] else None, zorder=3)
        ax.plot([st.suction[-1, 0] + sh[0], st.pressure[-1, 0] + sh[0]],
                [st.suction[-1, 1] + sh[1], st.pressure[-1, 1] + sh[1]], "k", lw=2, zorder=3)

    # throat lines characteristic net of each passage shown
    res = st.nozzle
    for k in ks:
        if k + 1 not in ks:
            continue
        sh = k * g
        ax.plot(res.inlet_line[:, 0] + sh[0], res.inlet_line[:, 1] + sh[1], "g--", lw=1.2,
                label="throat / MOC inlet line" if k == ks[0] else None, zorder=4)
        ax.plot(res.exit_line[:, 0] + sh[0], res.exit_line[:, 1] + sh[1], "m--", lw=1.0,
                label="MOC exit line" if k == ks[0] else None, zorder=4)
        if show_net:
            for ln in res.lines_plus:
                if len(ln) > 1:
                    ax.plot(ln[:, 0] + sh[0], ln[:, 1] + sh[1], color="tab:red", lw=0.3, alpha=0.5)
            for ln in res.lines_minus:
                if len(ln) > 1:
                    ax.plot(ln[:, 0] + sh[0], ln[:, 1] + sh[1], color="tab:blue", lw=0.3, alpha=0.5)

    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel("x (axial)")
    ax.set_ylabel("y (tangential)")
    ax.set_title(title or f"Stator cascade  (s = {st.info['pitch']:g}, N = {N})")
    ax.grid(alpha=0.25)
    ax.legend(loc="best")
    plt.tight_layout()
    return fig, ax


def _min_dist_to_polyline(P, B):
    """Minimum distance from each point in P (n,2) to the polyline B (m,2), via point-to-segment distance."""
    a = B[:-1][None, :, :]
    ab = (B[1:] - B[:-1])[None, :, :]
    ap = P[:, None, :] - a
    denom = np.maximum((ab * ab).sum(-1), 1e-30)
    t = np.clip((ap * ab).sum(-1) / denom, 0.0, 1.0)
    proj = a + t[..., None] * ab
    d2 = ((P[:, None, :] - proj) ** 2).sum(-1)
    return np.sqrt(d2.min(axis=1))


def plot_area_dist(st, n_pts=400, span=1.0, normalize=False, title=None):
    """
    Passage area distribution: for each point on the pressure surface of blade k+1
    (blade-0 pressure surface shifted up one pitch), the minimum distance to the
    suction surface of blade k, plotted against x/c of the pressure surface.

    n_pts: number of points the pressure surface is resampled to (by arc length)
    span: blade span / depth, so area = min distance * span (default 1 -> area per unit depth)
    normalize: if True, divide by the throat area (h_i * span), i.e. plot A / A_throat
    Returns fig, ax, x_c, A.
    """
    prs = _resample(st.pressure, n_pts)   # LE -> TE
    suc = st.suction
    g = st.pitch_vec

    x_le, x_te = st.pressure[:, 0].min(), st.pressure[:, 0].max()
    x_c = (prs[:, 0] - x_le) / (x_te - x_le)

    # the pressure surface of the next blade faces the suction surface of blade 0
    w = _min_dist_to_polyline(prs + g, suc)
    A = w * span
    A_throat = st.info["throat_h"] * span
    if normalize:
        A = A / A_throat

    i_min = int(np.argmin(A))
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(x_c, A, color="tab:blue", lw=2, label="min. passage area")
    ax.axhline(1.0 if normalize else A_throat, color="g", ls="--", lw=1.2,
               label="throat (h_i)")
    ax.plot(x_c[i_min], A[i_min], "ro", zorder=5,
            label=f"minimum = {A[i_min]:.4g} at x/c = {x_c[i_min]:.3f}")
    ax.set_xlabel("x/c (pressure surface)")
    ax.set_ylabel("A / A_throat" if normalize else "minimum area (distance x span)")
    ax.set_title(title or "Passage area distribution")
    ax.grid(alpha=0.25)
    ax.legend(loc="best")
    plt.tight_layout()
    return fig, ax, x_c, A

def print_stator_report(st):
    i = st.info
    print(f"pitch s = {i['pitch']:g}, N = {i['N']}  ->  implied mean radius = {i['mean_radius']:.3f}")
    print(f"throat height h_i = {i['throat_h']:g}, min blade-to-blade gap = {i['min_gap']:.4f}")
    print(f"blade thickness at throat start (normal to inlet flow) = {i['blade_thickness_at_throat']:.4f}")
    print(f"trailing-edge thickness (axial plane) = {i['te_thickness_axial_plane']:.4f}")
    print(f"LE centre = ({i['le_center'][0]:.4f}, {i['le_center'][1]:.4f}), "
          f"r_le = {st.r_le:g}, LE distance upstream of throat = {i['le_dist']:.4f}")
    print(f"axial chord = {i['axial_chord']:.4f}, axial solidity = {i['solidity_axial']:.4f}")
    for w in i["warnings"]:
        print("WARNING:", w)
