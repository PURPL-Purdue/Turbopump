"""
Bezier defined blade for continuous curvature 
Author: Amanjyoti Mridha
"""

import numpy as np
import math
import plotly.graph_objects as go
from scipy.optimize import minimize
import warnings


def unit_tangent(angle_deg):
    return np.array([np.cos(np.radians(angle_deg)), np.sin(np.radians(angle_deg))])

def rotate_vec(vec, angle_deg):
    angle_rad = np.radians(angle_deg)
    return np.array([vec[0] * np.cos(angle_rad) - vec[1] * np.sin(angle_rad),
                     vec[0] * np.sin(angle_rad) + vec[1] * np.cos(angle_rad)])


def get_intersect(vec1, vec2, p1, p2):
    """Intersection of the lines p1 + s*vec1 and p2 + u*vec2 (REPLACES the old get_intersect)."""

    #     if np.dot(vec1, vec2) == 0: # should be cross
    #         raise ValueError("Lines are parallel and do not intersect.")
    #     rhs = np.array([p2[0] - p1[0], p2[1] - p1[1]])
    #     t = np.linalg.solve(np.array([vec1, vec2]).T, rhs)
    #     return p1 + t[0] * vec1

    vec1, vec2 = np.asarray(vec1, float), np.asarray(vec2, float)
    A = np.array([vec1, vec2]).T
    # det(A) = 2D cross product: zero only when the lines are parallel
    if abs(np.linalg.det(A)) < 1e-12 * np.linalg.norm(vec1) * np.linalg.norm(vec2):
        raise ValueError("Lines are parallel and do not intersect.")
    t = np.linalg.solve(A, np.asarray(p2, float) - np.asarray(p1, float))
    return np.asarray(p1, float) + t[0] * vec1


def bez3(P, t): # cubic bezier curve
    t = np.atleast_1d(t)[:, None]
    u = 1 - t
    return u**3 * P[0] + 3 * u**2 * t * P[1] + 3 * u * t**2 * P[2] + t**3 * P[3]


def bez3_d1(P, t): # first derivative of bez3
    t = np.atleast_1d(t)[:, None]
    u = 1 - t
    return 3 * (u**2 * (P[1] - P[0]) + 2 * u * t * (P[2] - P[1]) + t**2 * (P[3] - P[2]))


def bez3_d2(P, t): # second derivative of bez3
    t = np.atleast_1d(t)[:, None]
    return 6 * ((1 - t) * (P[2] - 2 * P[1] + P[0]) + t * (P[3] - 2 * P[2] + P[1]))


def bez2(P, t): # quadratic bezier curve
    t = np.atleast_1d(t)[:, None]
    u = 1 - t
    return u**2 * P[0] + 2 * u * t * P[1] + t**2 * P[2]


def bez2_d1(P, t): # first derivative of bez2
    t = np.atleast_1d(t)[:, None]
    u = 1 - t
    return 2 * (u * (P[1] - P[0]) + t * (P[2] - P[1]))


def bez2_d2(P, t): # second derivative of bez2
    t = np.atleast_1d(t)[:, None]
    return 2 * (P[2] - 2 * P[1] + P[0])

def bezn(P, t): # general bezier curve of degree n
    P = np.asarray(P, dtype=float)
    t = np.atleast_1d(t)[:, None]
    n = len(P) - 1
    u = 1 - t
    i = np.arange(n + 1)
    coeffs = np.array([math.comb(n, i) for i in range(n + 1)])
    B = coeffs * (u ** (n - i)) * (t ** i)
    return B @ P

def bezn_d1(P, t): # first derivative of bezn
    P = np.asarray(P, dtype=float)
    t = np.atleast_1d(t)[:, None]
    n = len(P) - 1
    u = 1 - t
    i = np.arange(n)
    coeffs = np.array([math.comb(n - 1, i) for i in range(n)])
    Bd = coeffs * (u ** (n - 1 - i)) * (t ** i)
    return n * Bd @ (P[1:] - P[:-1])

def bezn_d2(P, t): # second derivative of bezn
    P = np.asarray(P, dtype=float)
    t = np.atleast_1d(t)[:, None]
    n = len(P) - 1
    u = 1 - t
    i = np.arange(n - 1)
    coeffs = np.array([math.comb(n - 2, i) for i in range(n - 1)])
    Bdd = coeffs * (u ** (n - 2 - i)) * (t ** i)
    return n * (n - 1) * Bdd @ (P[2:] - 2 * P[1:-1] + P[:-2])

# def bez2_curvature(P, t):
#     d1 = bez2_d1(P, t)
#     d2 = bez2_d2(P, t)
#     dx, dy = d1[:, 0], d1[:, 1]
#     ddx, ddy = d2[:, 0], d2[:, 1]
#     return np.abs(dx * ddy - dy * ddx) / (dx**2 + dy**2)**(3/2)

# def bez3_curvature(P, t):
#     d1 = bez3_d1(P, t)
#     d2 = bez3_d2(P, t)
#     dx, dy = d1[:, 0], d1[:, 1]
#     ddx, ddy = d2[:, 0], d2[:, 1]
#     return np.abs(dx * ddy - dy * ddx) / (dx**2 + dy**2)**(3/2)

def bez2_curvature(P, t):
    d1 = bez2_d1(P, t)
    # d2 = bez2_d2(P, t)
    d2 = np.broadcast_to(bez2_d2(P, t), d1.shape)
    cross = d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0]
    speed_sq = np.sum(d1**2, axis=1)
    return np.divide(np.abs(cross), speed_sq**1.5,
                     out=np.full_like(speed_sq, np.nan),
                     where=speed_sq > 1e-14)

def bez3_curvature(P, t):
    d1 = bez3_d1(P, t)
    d2 = bez3_d2(P, t)
    cross = d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0]
    speed_sq = np.sum(d1**2, axis=1)
    return np.divide(np.abs(cross), speed_sq**1.5,
                     out=np.full_like(speed_sq, np.nan),
                     where=speed_sq > 1e-14)

def bezn_curvature(P, t):
    d1 = bezn_d1(P, t)
    d2 = bezn_d2(P, t)
    cross = d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0]
    speed_sq = np.sum(d1**2, axis=1)
    return np.divide(np.abs(cross), speed_sq**1.5,
                     out=np.full_like(speed_sq, np.nan),
                     where=speed_sq > 1e-14)

def three_pt_arc(p1, p2, cp, n_points, cw=True):
    """arc from start,end, and center point"""
    theta1 = np.arctan2(p1[1] - cp[1], p1[0] - cp[0])
    theta2 = np.arctan2(p2[1] - cp[1], p2[0] - cp[0])
    radius = np.linalg.norm(p1 - cp)
    if cw and theta2 > theta1:
        theta2 -= 2 * np.pi
    elif not cw and theta2 < theta1:
        theta2 += 2 * np.pi
    thetas = np.linspace(theta1, theta2, n_points)
    return np.column_stack([cp[0] + radius * np.cos(thetas), cp[1] + radius * np.sin(thetas)])

def arc_eval(c, r, th1, th2, t):
    """Points, 1st and 2nd derivatives (w.r.t. t in [0,1]) of a circular arc th1 -> th2."""
    t = np.atleast_1d(t).astype(float)
    dth = th2 - th1
    th = th1 + dth * t
    cs, sn = np.cos(th), np.sin(th)
    pts = np.column_stack([c[0] + r * cs, c[1] + r * sn])
    d1 = r * dth * np.column_stack([-sn, cs])
    d2 = -r * dth ** 2 * np.column_stack([cs, sn])
    return pts, d1, d2


def bez_eval(P, t):
    """Points, 1st and 2nd derivatives of a degree 1/2/3 Bezier (shape (len(t), 2))."""
    P = np.asarray(P, dtype=float)
    t = np.atleast_1d(t).astype(float)
    if len(P) == 4:
        pts, d1, d2 = bez3(P, t), bez3_d1(P, t), bez3_d2(P, t)
    elif len(P) == 3:
        pts, d1, d2 = bez2(P, t), bez2_d1(P, t), bez2_d2(P, t)
    elif len(P) == 2:
        pts = P[0] + t[:, None] * (P[1] - P[0])
        d1, d2 = P[1] - P[0], np.zeros(2)
    elif len(P) > 1:
        pts = bezn(P, t)
        d1 = bezn_d1(P, t)
        d2 = bezn_d2(P, t)
    else:
        raise ValueError("Only degree 1, 2, 3, and higher degree Bezier curves are supported.")
    return pts, np.broadcast_to(d1, pts.shape), np.broadcast_to(d2, pts.shape)


def signed_curvature(d1, d2):
    """Signed curvature. Signed (not abs) so that continuity across joins is
    checked properly: an inflection or a sign flip shows up as a jump"""
    cross = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    speed_sq = np.sum(d1 ** 2, axis=1)
    return np.divide(cross, speed_sq ** 1.5,
                     out=np.full_like(speed_sq, np.nan), where=speed_sq > 1e-14)


def blade_to_3d(blade_spans, r_in, r_out, z_in=None,
                wrap=True, x_is_meridional=True):
    """
    Convert 2D span profiles into 3D points.

    Each blade has x_lower, x_upper, y_lower, y_upper. The profile's min x sits
    at radius r_in[i] and its max x at radius r_out[i]; x runs along the slanted
    (conical) surface between them, and y is the tangential offset.

    Parameters
    ----------
    blade_spans : sequence of blade objects (hub -> tip)
    r_in, r_out : array-like, radius at min-x / max-x of each span
    z_in        : array-like, axial position of the min-x point of each span
                  (default 0 for all spans)
    wrap        : True  -> y is arc length, wrapped around the cone (theta = y / r)
                  False -> y is a straight Cartesian offset on a flat slanted plane
    x_is_meridional : True  -> x is distance along the slanted line, so
                              dz = sqrt(L^2 - (r_out - r_in)^2)
                      False -> x is the axial coordinate, so dz = L

    Returns
    -------
    list of dicts, one per span:
        {"lower": (N,3), "upper": (M,3)}  columns are X, Y, Z
    """
    n = len(blade_spans)
    r_in = np.asarray(r_in, float)
    r_out = np.asarray(r_out, float)
    z_in = np.zeros(n) if z_in is None else np.asarray(z_in, float)

    def _map(x, y, x0, x1, r0, r1, z0):
        L = x1 - x0
        s = (x - x0) / L
        r = r0 + s * (r1 - r0)
        dz = np.sqrt(max(L**2 - (r1 - r0)**2, 0.0)) if x_is_meridional else L
        z = z0 + s * dz
        if wrap:
            th = y / r
            return np.column_stack([r * np.cos(th), r * np.sin(th), z])
        return np.column_stack([r, y, z])

    out = []
    for i, b in enumerate(blade_spans):
        xl, xu = np.asarray(b.x_lower, float), np.asarray(b.x_upper, float)
        yl, yu = np.asarray(b.y_lower, float), np.asarray(b.y_upper, float)
        x0 = min(xl.min(), xu.min())
        x1 = max(xl.max(), xu.max())
        args = (x0, x1, r_in[i], r_out[i], z_in[i])
        out.append({"lower": _map(xl, yl, *args),
                    "upper": _map(xu, yu, *args)})
    return out


def plot_blade_3d(points, show_surfaces=True, show_sections=True,
                  title="Blade 3D"):
    """
    points : output of blade_to_3d
    Surfaces are drawn only if every span has the same number of points
    (otherwise only the section outlines are drawn).
    """
    fig = go.Figure()

    if show_surfaces:
        for side, cs in (("lower", "Blues"), ("upper", "Reds")):
            try:
                A = np.stack([p[side] for p in points])  # (n_spans, N, 3)
            except ValueError:
                continue  # ragged point counts
            fig.add_trace(go.Surface(
                x=A[..., 0], y=A[..., 1], z=A[..., 2],
                colorscale=cs, showscale=False, opacity=0.9,
                name=side, showlegend=True))

    if show_sections:
        for i, p in enumerate(points):
            # closed outline: lower LE->TE, then upper TE->LE
            loop = np.vstack([p["lower"], p["upper"][::-1], p["lower"][:1]])
            fig.add_trace(go.Scatter3d(
                x=loop[:, 0], y=loop[:, 1], z=loop[:, 2],
                mode="lines", line=dict(color="black", width=3),
                name=f"span {i}", showlegend=False))

    fig.update_layout(title=title,
                      scene=dict(aspectmode="data",
                                 xaxis_title="X", yaxis_title="Y",
                                 zaxis_title="Z"))
    return fig


def plot_hub_tip_2d(blade_spans, normalize_x=False, title="Hub vs Tip profile"):
    """
    Overlay the first (hub) and last (tip) 2D profiles.
    normalize_x=True shifts each profile so its min x is 0.
    """
    fig = go.Figure()
    mid_idx = len(blade_spans) // 2
    for b, label, color in ((blade_spans[0], "hub", "royalblue"),
                            (blade_spans[mid_idx], "mid", "darkorange"),
                            (blade_spans[-1], "tip", "crimson")):
        xl, xu = np.asarray(b.x_lower), np.asarray(b.x_upper)
        yl, yu = np.asarray(b.y_lower), np.asarray(b.y_upper)
        if normalize_x:
            x0 = min(xl.min(), xu.min())
            xl, xu = xl - x0, xu - x0
        # single closed outline
        x = np.concatenate([xl, xu[::-1], xl[:1]])
        y = np.concatenate([yl, yu[::-1], yl[:1]])
        fig.add_trace(go.Scatter(x=x, y=y, mode="lines",
                                 line=dict(color=color, width=2), name=label))

    fig.update_layout(title=title, xaxis_title="x", yaxis_title="y",
                      yaxis=dict(scaleanchor="x", scaleratio=1))
    return fig

def calc_arc_length(x, y):
    """
    Calculate the arc length of a curve defined by points (x, y).
    """
    dx = np.diff(x)
    dy = np.diff(y)
    ds = np.sqrt(dx**2 + dy**2)
    return np.sum(ds)
