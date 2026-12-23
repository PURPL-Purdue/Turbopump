"""
2D cross-section steady solid heat conduction solver for a symmetric half-channel.

Solves the nonlinear steady conduction PDE:

    div(k_w(T) grad(T)) = 0

on the half-channel cross-section at one axial station:
    y in [0, pitch/2]            (y = 0 channel center, y = pitch/2 rib/land center)
    z in [0, t_w + h + t_jacket] (z = 0 hot-gas wall, z = t_w channel floor,
                                  z = t_w + h channel roof, z = z_max outer jacket)
with the rectangular coolant channel cutout y in [0, w/2], z in [t_w, t_w + h].

Geometry choice: Cartesian cross-section with pitch = 2*pi*(r + t_w)/N (channel
floor pitch, matching chan["b"] in jacket/geometry.py). Reasons:
  1. Consistent with the 1D solver's heated width b = 2*pi*(r + t_w)/N and
     floor land width land = b - w.
  2. Exact planar 1D analytical limit as land -> 0 (w -> pitch), matching
     WallConductivity.solve_T_wl() to machine precision.
  3. Orthogonal structured finite-volume grid aligned exactly with every wall
     and symmetry plane (zero stair-stepping).
Cylindrical divergence across t_w is ~1.2% in the chamber (r = 56 mm) and ~3-4%
at the throat (r = 22.9 mm); Cartesian pitch at r + t_w is slightly conservative
(higher hot-wall area) at the throat.

Numerical method: Kirchhoff transform Theta(T) = int_{T_0}^{T} k_w(tau) dtau
maps div(k_w(T) grad(T)) = 0 exactly to Laplace's equation laplacian(Theta) = 0
inside the solid. Finite-volume discretization produces a constant, strictly
conservative symmetric positive-semidefinite interior matrix (zero k(T)
linearization error inside the solid). Nonlinear Robin boundary conditions on
the hot-gas wall (live Bartz h_g(T_wg)) and wetted channel walls (h_floor,
h_side, h_roof) are solved with exact tangent Newton linearization. The matrix
is symmetric positive definite and narrow-banded (cells numbered along z), so
each step is one banded Cholesky solve (scipy.linalg.solveh_banded).

Coolant side: when h_l is a correlation h_l(T_wall), each wetted face (floor,
sidewall, roof) gets its own h_l from its own area-averaged wall temperature.
Not one h_l from the average over the whole perimeter: that average mixes the
hot floor with the cold roof and can land on the property spike at T_pc even
though no face is there. h_l(T) dips near T_pc, so a face there can balance at
more than one temperature; the hottest solution is the one returned.

Pure physics: no config reads.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.linalg import solveh_banded
from scipy.optimize import brentq, minimize_scalar

from materials import WallConductivity


@dataclass(frozen=True)
class Conduction2DResult:
    """2D cross-section conduction solution at one axial station."""
    T_wg_ch: float          # K       hot-gas wall temperature at channel centerline (y = 0)
    T_wg_rib: float         # K       hot-gas wall temperature at land/rib centerline (y = pitch/2)
    T_wg_avg: float         # K       area-averaged hot-gas wall temperature
    T_wg_max: float         # K       peak hot-gas wall temperature across [0, pitch/2]
    dT_rib: float           # K       T_wg_rib - T_wg_ch (positive = hot spot over rib)
    T_wl_max: float         # K       peak wetted channel-wall temperature
    T_wl_floor_avg: float   # K       area-averaged channel floor temperature
    T_wl_side_avg: float    # K       area-averaged channel sidewall temperature
    T_wl_roof_avg: float    # K       area-averaged channel roof temperature
    T_wl_wet_avg: float     # K       area-averaged temperature over all wetted channel walls
    T_jacket_max: float     # K       peak outer closeout jacket surface temperature
    q_hot_avg: float        # W/m^2   area-averaged hot-gas wall heat flux Q_hot / (pitch/2)
    Q_hot: float            # W/m     total half-sector heat input per unit axial length
    Q_wet: float            # W/m     total half-sector coolant heat removal per unit axial length
    q_balance_err: float    # -       |Q_hot - Q_wet| / |Q_hot|
    frac_floor: float       # -       Q_floor / Q_wet
    frac_side: float        # -       Q_side / Q_wet
    frac_roof: float        # -       Q_roof / Q_wet
    h_g_avg: float          # W/m^2-K area-averaged gas-side HTC across hot wall
    h_l_avg: float          # W/m^2-K area-averaged coolant-side HTC across wetted perimeter
    h_floor: float          # W/m^2-K HTC on the channel floor
    h_side: float           # W/m^2-K HTC on the sidewall (nan if there is none)
    h_roof: float           # W/m^2-K HTC on the roof (nan if there is none)
    h_l_err: float          # -       worst face |h_l(T_face) - h_face| / h_face (0 if h given)
    n_iter: int             # -       nonlinear Newton iterations taken
    n_cells: int            # -       number of active solid control volumes
    T_faces: tuple          # K       (hot, wetted) face temperatures: T_init for the next station


def _graded_edges(a: float, b: float, n: int, stretch: float = 1.0) -> np.ndarray:
    """n cells spanning [a, b] with last_width / first_width == stretch.

    stretch > 1 clusters cells near a; 0 < stretch < 1 clusters cells near b.
    Keeping `stretch` constant across mesh_scale gives true geometric cell
    halving (second-order grid convergence) when n doubles.
    """
    if n <= 0 or b <= a:
        return np.array([a], dtype=float)
    if n == 1 or abs(stretch - 1.0) < 1e-12:
        return np.linspace(a, b, n + 1)
    r = stretch ** (1.0 / (n - 1))
    w = r ** np.arange(n, dtype=float)
    s = np.concatenate(([0.0], np.cumsum(w)))
    return a + (b - a) * (s / s[-1])


def _k_and_theta(k_w: WallConductivity, T: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized k_w(T) [W/(m*K)] and Kirchhoff potential Theta(T) [W/m]."""
    T = np.asarray(T, dtype=float)
    if k_w.k_const is not None:
        k = np.full_like(T, k_w.k_const)
        return k, k_w.k_const * T

    ts = np.asarray(k_w.T_grid, dtype=float)
    ks = np.asarray(k_w.k_grid, dtype=float)
    ig = np.asarray(k_w.I_grid, dtype=float)

    k = np.interp(T, ts, ks)  # clamps cleanly at endpoints

    idx = np.searchsorted(ts, T, side="right") - 1
    idx = np.clip(idx, 0, len(ts) - 2)
    dt = T - ts[idx]
    theta = ig[idx] + 0.5 * (ks[idx] + k) * dt

    lo = T <= ts[0]
    if np.any(lo):
        theta[lo] = ks[0] * (T[lo] - ts[0])
    hi = T >= ts[-1]
    if np.any(hi):
        theta[hi] = ig[-1] + ks[-1] * (T[hi] - ts[-1])
    return k, theta


def _inv_theta(k_w: WallConductivity, K: np.ndarray) -> np.ndarray:
    """Vectorized inverse of Kirchhoff potential Theta(T) = K."""
    K = np.asarray(K, dtype=float)
    if k_w.k_const is not None:
        return K / k_w.k_const

    ts = np.asarray(k_w.T_grid, dtype=float)
    ks = np.asarray(k_w.k_grid, dtype=float)
    ig = np.asarray(k_w.I_grid, dtype=float)

    idx = np.searchsorted(ig, K, side="right") - 1
    idx = np.clip(idx, 0, len(ts) - 2)
    dK = K - ig[idx]
    slope = (ks[idx + 1] - ks[idx]) / (ts[idx + 1] - ts[idx])
    disc = np.maximum(0.0, ks[idx] * ks[idx] + 2.0 * slope * dK)
    T = ts[idx] + 2.0 * dK / (ks[idx] + np.sqrt(disc))

    lo = K <= 0.0
    if np.any(lo):
        T[lo] = ts[0] + K[lo] / ks[0]
    hi = K >= ig[-1]
    if np.any(hi):
        T[hi] = ts[-1] + (K[hi] - ig[-1]) / ks[-1]
    return T


def _build_mesh(w_half: float, half_pitch: float, t_w: float, h: float, t_jacket: float,
                mesh_scale: int = 1):
    """Build orthogonal FVM grid & interior Kirchhoff Laplacian (lower banded storage)."""
    ms = max(1, int(mesh_scale))
    land_half = max(0.0, half_pitch - w_half)

    ny_ch = max(4, 16 * ms)
    if land_half <= 1e-12:
        ny_rib = 0
    elif land_half < 0.02 * t_w:
        ny_rib = 1
    else:
        ny_rib = max(4, 18 * ms)
    nz_wall = max(4, 16 * ms)
    nz_fin = max(4, 22 * ms) if (land_half > 1e-12 and h > 1e-12) else 0
    nz_jk = max(3, 8 * ms) if (land_half > 1e-12 and t_jacket > 1e-12) else 0

    # Cluster smoothly toward the re-entrant channel corner (y = w/2, z = t_w);
    # avoid extreme aspect ratios when the rib is microscopic (land -> 0 limit).
    y_ch = _graded_edges(0.0, w_half, ny_ch, stretch=0.10 if land_half >= 0.02 * t_w else 1.0)
    if ny_rib > 0:
        rib_stretch = 20.0 if land_half >= 0.02 * t_w else 1.0
        y_rib = _graded_edges(w_half, half_pitch, ny_rib, stretch=rib_stretch)
        y_edges = np.concatenate((y_ch, y_rib[1:]))
    else:
        y_edges = y_ch

    z_wall = _graded_edges(0.0, t_w, nz_wall, stretch=0.12)
    z_parts = [z_wall]
    if nz_fin > 0:
        z_parts.append(_graded_edges(t_w, t_w + h, nz_fin, stretch=30.0)[1:])
    if nz_jk > 0:
        z_parts.append(_graded_edges(t_w + h, t_w + h + t_jacket, nz_jk, stretch=6.0)[1:])
    z_edges = np.concatenate(z_parts)

    dy = np.diff(y_edges)
    dz = np.diff(z_edges)
    ny, nz = len(dy), len(dz)

    # Active solid mask: exclude coolant channel cutout (i < ny_ch, nz_wall <= j < nz_wall + nz_fin)
    solid = np.ones((ny, nz), dtype=bool)
    if nz_fin > 0:
        solid[:ny_ch, nz_wall:nz_wall + nz_fin] = False

    cell_id = np.full((ny, nz), -1, dtype=np.int32)
    active_ij = np.argwhere(solid)
    n_cells = len(active_ij)
    cell_id[solid] = np.arange(n_cells, dtype=np.int32)

    # Interior faces (vectorized over all solid-solid pairs)
    # 1. Horizontal pairs: (i, j) <-> (i+1, j)
    m_e = solid[:-1, :] & solid[1:, :]
    ie, je = np.nonzero(m_e)
    p_e = cell_id[ie, je]
    q_e = cell_id[ie + 1, je]
    t_e = dz[je] / (0.5 * (dy[ie] + dy[ie + 1]))

    # 2. Vertical pairs: (i, j) <-> (i, j+1)
    m_n = solid[:, :-1] & solid[:, 1:]
    in_, jn = np.nonzero(m_n)
    p_n = cell_id[in_, jn]
    q_n = cell_id[in_, jn + 1]
    t_n = dy[in_] / (0.5 * (dz[jn] + dz[jn + 1]))

    p_all = np.concatenate((p_e, p_n))
    q_all = np.concatenate((q_e, q_n))
    t_all = np.concatenate((t_e, t_n))

    # Lower banded storage of the symmetric interior matrix: band[q - p, p] = A[q, p].
    # p < q for every pair because cells are numbered along z first, then y.
    band = np.zeros((int(np.max(q_all - p_all)) + 1, n_cells), dtype=float)
    np.add.at(band[0], p_all, t_all)
    np.add.at(band[0], q_all, t_all)
    band[q_all - p_all, p_all] = -t_all

    # Boundary face tables: (cell_idx, area, delta)
    # Hot wall: j == 0, all i
    hot_cells = cell_id[:, 0].copy()
    hot_area = dy.copy()
    hot_delta = np.full(ny, 0.5 * dz[0], dtype=float)

    # Channel floor: i < ny_ch, j == nz_wall - 1 (top face of hot wall under channel)
    flr_cells = cell_id[:ny_ch, nz_wall - 1].copy()
    flr_area = dy[:ny_ch].copy()
    flr_delta = np.full(ny_ch, 0.5 * dz[nz_wall - 1], dtype=float)

    # Channel sidewall: i == ny_ch, nz_wall <= j < nz_wall + nz_fin (left face of rib)
    if ny_rib > 0 and nz_fin > 0:
        side_cells = cell_id[ny_ch, nz_wall:nz_wall + nz_fin].copy()
        side_area = dz[nz_wall:nz_wall + nz_fin].copy()
        side_delta = np.full(nz_fin, 0.5 * dy[ny_ch], dtype=float)
    else:
        side_cells = np.empty(0, dtype=np.int32)
        side_area = np.empty(0, dtype=float)
        side_delta = np.empty(0, dtype=float)

    # Channel roof: i < ny_ch, j == nz_wall + nz_fin (bottom face of closeout jacket)
    if nz_jk > 0:
        roof_cells = cell_id[:ny_ch, nz_wall + nz_fin].copy()
        roof_area = dy[:ny_ch].copy()
        roof_delta = np.full(ny_ch, 0.5 * dz[nz_wall + nz_fin], dtype=float)
    else:
        roof_cells = np.empty(0, dtype=np.int32)
        roof_area = np.empty(0, dtype=float)
        roof_delta = np.empty(0, dtype=float)

    # Outer jacket top surface cells: j == nz - 1 (where solid)
    top_cells = cell_id[solid[:, -1], -1].copy()

    return dict(
        band=band, n_cells=n_cells,
        hot=(hot_cells, hot_area, hot_delta),
        floor=(flr_cells, flr_area, flr_delta),
        side=(side_cells, side_area, side_delta),
        roof=(roof_cells, roof_area, roof_delta),
        top_cells=top_cells,
    )


def _solve_wet_faces(k_w: WallConductivity, Theta_P: np.ndarray,
                     delta: np.ndarray, h_w: np.ndarray, T_l: float,
                     T_init: np.ndarray) -> np.ndarray:
    """Exact face temperature T_f solving Theta(T_f) + delta*h_w*(T_f - T_l) = Theta_P."""
    T = T_init.copy()
    for _ in range(8):
        k, th = _k_and_theta(k_w, T)
        res = th + delta * h_w * (T - T_l) - Theta_P
        dT = res / (k + delta * h_w)
        T -= dT
        if np.max(np.abs(dT)) < 1e-12:
            break
    return T


def _solve_hot_faces(k_w: WallConductivity, Theta_P: np.ndarray,
                     delta: np.ndarray, h_g_fn, T_r: float,
                     T_init: np.ndarray) -> np.ndarray:
    """Exact face temperature T_f solving Theta(T_f) - delta*h_g(T_f)*(T_r - T_f) = Theta_P."""
    T = T_init.copy()
    eps = 1e-3
    for _ in range(10):
        k, th = _k_and_theta(k_w, T)
        hg = np.asarray(h_g_fn(T), dtype=float)
        dhg = (np.asarray(h_g_fn(T + eps), dtype=float) - hg) / eps
        res = th - delta * hg * (T_r - T) - Theta_P
        jac = k + delta * (hg - (T_r - T) * dhg)
        jac = np.maximum(jac, k + 0.5 * delta * hg)
        dT = res / jac
        T = np.clip(T - dT, 1.0, T_r)
        if np.max(np.abs(dT)) < 1e-12:
            break
    return T


def solve_2d_section(
    r: float,
    t_w: float,
    w: float,
    h: float,
    N: int,
    t_jacket: float,
    T_r: float,
    h_g_fn,
    T_l: float,
    h_l: float,
    k_w,
    *,
    h_floor: float | None = None,
    h_side: float | None = None,
    h_roof: float | None = None,
    pitch: float | None = None,
    mesh_scale: int = 1,
    tol_T: float = 1e-7,
    tol_bal: float = 1e-11,
    tol_h: float = 1e-7,
    max_iter: int = 80,
    T_init: tuple[float, float] | None = None,
) -> Conduction2DResult:
    """
    Solve steady 2D solid conduction on the symmetric half-channel cross-section.

    Parameters
    ----------
    r, t_w, w, h, t_jacket : float [m]
        Hot-gas wall radius, hot-wall thickness, channel width, channel height,
        outer closeout jacket thickness (may be 0).
    N : int
        Number of channels around the circumference.
    T_r : float [K]
        Gas-side recovery temperature.
    h_g_fn : callable
        h_g_fn(T_wg_array) -> h_g [W/(m^2*K)] (live Bartz including hg_margin,
        or a constant callable for analytical checks).
    T_l : float [K]
        Local coolant bulk temperature.
    h_l : float or callable [W/(m^2*K)]
        Uniform coolant-side HTC (overridden by h_floor / h_side / h_roof if given),
        or a callable h_l(T_wall): each face then gets h_l at its own mean temperature.
    k_w : WallConductivity or float
        Wall thermal conductivity model k_w(T) [W/(m*K)].
    pitch : float or None [m]
        Full channel pitch (default 2*pi*(r + t_w)/N).
    mesh_scale : int
        Integer mesh refinement multiplier (1 = baseline ~1200 cells, 2 = 2x in y & z).
    """
    if not isinstance(k_w, WallConductivity):
        k_w = WallConductivity("constant", k_const=float(k_w))

    if pitch is None:
        pitch = 2.0 * math.pi * (r + t_w) / N
    half_pitch = 0.5 * float(pitch)
    w_half = min(0.5 * float(w), half_pitch)

    h_l_callable = callable(h_l) and h_floor is None and h_side is None and h_roof is None

    mesh = _build_mesh(w_half, half_pitch, float(t_w), float(h), float(t_jacket), mesh_scale)
    band = mesh["band"]
    n_cells = mesh["n_cells"]
    hot_c, hot_A, hot_d = mesh["hot"]
    flr_c, flr_A, flr_d = mesh["floor"]
    side_c, side_A, side_d = mesh["side"]
    roof_c, roof_A, roof_d = mesh["roof"]

    wet_c = np.concatenate((flr_c, side_c, roof_c))
    wet_A = np.concatenate((flr_A, side_A, roof_A))
    wet_d = np.concatenate((flr_d, side_d, roof_d))
    wet_A_tot = float(np.sum(wet_A))
    n_flr = len(flr_c)
    n_side = len(side_c)

    # Initial guess for boundary face temperatures (accepts scalars or matching arrays)
    if T_init is not None:
        th0, tw0 = T_init
        T_hot = (np.array(th0, dtype=float, copy=True)
                 if np.ndim(th0) == 1 and len(th0) == len(hot_c)
                 else np.full(len(hot_c), float(np.mean(th0)), dtype=float))
        T_wet = (np.array(tw0, dtype=float, copy=True)
                 if np.ndim(tw0) == 1 and len(tw0) == len(wet_c)
                 else np.full(len(wet_c), float(np.mean(tw0)), dtype=float))
    else:
        T_hot = np.full(len(hot_c), min(0.5 * (T_r + T_l), T_l + 400.0), dtype=float)
        T_wet = np.full(len(wet_c), T_l + 150.0, dtype=float)

    n_roof = len(roof_c)
    faces = [f for f in (slice(0, n_flr), slice(n_flr, n_flr + n_side),
                         slice(n_flr + n_side, n_flr + n_side + n_roof)) if f.stop > f.start]
    if h_l_callable:
        wet_h = np.empty(len(wet_c), dtype=float)
        for f in faces:
            wet_h[f] = float(h_l(float(np.sum(wet_A[f] * T_wet[f]) / np.sum(wet_A[f]))))
    else:
        hf = float(h_l if h_floor is None else h_floor)
        hs = float(h_l if h_side is None else h_side)
        hr = float(h_l if h_roof is None else h_roof)
        wet_h = np.concatenate((
            np.full(n_flr, hf, dtype=float),
            np.full(n_side, hs, dtype=float),
            np.full(n_roof, hr, dtype=float),
        ))

    eps = 1e-3
    Theta = np.zeros(n_cells, dtype=float)
    n_iter = 0
    q_bal = 1.0
    h_l_err = 0.0
    A = band.copy()

    def _solve_fixed_hl() -> None:
        nonlocal Theta, T_hot, T_wet, n_iter, q_bal
        for _ in range(max_iter):
            n_iter += 1
            diag_bc = np.zeros(n_cells, dtype=float)
            rhs = np.zeros(n_cells, dtype=float)

            # Hot-wall exact Newton Robin linearization in Theta-space
            kh, th_h = _k_and_theta(k_w, T_hot)
            hg = np.asarray(h_g_fn(T_hot), dtype=float)
            dhg = (np.asarray(h_g_fn(T_hot + eps), dtype=float) - hg) / eps
            q0 = hg * (T_r - T_hot)
            sg = np.maximum(hg - (T_r - T_hot) * dhg, 0.5 * hg)
            denom_h = kh + hot_d * sg
            gh = sg / denom_h
            np.add.at(diag_bc, hot_c, hot_A * gh)
            np.add.at(rhs, hot_c, hot_A * (gh * th_h + (kh / denom_h) * q0))

            # Wetted-wall exact Newton Robin linearization in Theta-space
            kw, th_w = _k_and_theta(k_w, T_wet)
            gw = wet_h / (kw + wet_d * wet_h)
            np.add.at(diag_bc, wet_c, wet_A * gw)
            np.add.at(rhs, wet_c, wet_A * gw * (th_w - kw * (T_wet - T_l)))

            A[0] = band[0] + diag_bc
            Theta = solveh_banded(A, rhs, lower=True, check_finite=False)

            # Recover exact face temperatures from updated cell-center Kirchhoff potentials
            T_hot_new = _solve_hot_faces(k_w, Theta[hot_c], hot_d, h_g_fn, T_r, T_hot)
            T_wet_new = _solve_wet_faces(k_w, Theta[wet_c], wet_d, wet_h, T_l, T_wet)

            dT_max = max(float(np.max(np.abs(T_hot_new - T_hot))),
                         float(np.max(np.abs(T_wet_new - T_wet))))
            T_hot, T_wet = T_hot_new, T_wet_new

            hg_cur = np.asarray(h_g_fn(T_hot), dtype=float)
            Q_hot = float(np.sum(hot_A * hg_cur * (T_r - T_hot)))
            Q_wet = float(np.sum(wet_A * wet_h * (T_wet - T_l)))
            q_bal = abs(Q_hot - Q_wet) / max(abs(Q_hot), 1e-30)

            if dT_max < tol_T and q_bal < tol_bal:
                break

    if not h_l_callable:
        _solve_fixed_hl()
    else:
        # One h per face, h_face = h_l(mean T of that face). Broyden on the (up to 3)
        # face values, starting from plain substitution. A step that made things worse
        # is halved back toward the best point, so the kink in h_l at T_pc can't make it cycle.
        def _g(hv):
            for f, v in zip(faces, hv):
                wet_h[f] = v
            _solve_fixed_hl()
            return np.array([float(h_l(float(np.sum(wet_A[f] * T_wet[f]) / np.sum(wet_A[f]))))
                             for f in faces]) - hv

        hv = np.array([wet_h[f.start] for f in faces])
        g = _g(hv)
        h_l_err = float(np.max(np.abs(g) / hv))
        J = -np.eye(len(hv))
        for _ in range(20):
            if h_l_err < tol_h:
                break
            try:
                step = -np.linalg.solve(J, g)
            except np.linalg.LinAlgError:
                step = g.copy()
            if not np.all(np.isfinite(step)) or np.any(step * g < 0):
                step = 0.5 * g                           # unusable step: damped substitution instead
                J = -2.0 * np.eye(len(hv))
            step = np.clip(step, -0.3 * hv, 0.3 * hv)
            for _ in range(6):
                hv_new = hv + step
                g_new = _g(hv_new)
                err_new = float(np.max(np.abs(g_new) / hv_new))
                dg = g_new - g
                J += np.outer(dg - J @ step, step) / float(step @ step)
                if err_new < h_l_err:
                    break
                step = 0.5 * step
            hv, g, h_l_err = hv_new, g_new, err_new

        # Near T_pc h_l(T) dips, so a face there can have a near-miss (Broyden stalls) or
        # more than one solution. Both need h_l falling with T faster than the wall
        # responds. Then bracket that face: scan its h upward from the hot side, the other
        # faces solved for each value, and take the first crossing = the hottest solution.
        state = hv.copy()

        def _g_face(v, m, tol=0.1 * tol_h):
            # g of face m with its h set to v and the other faces converged (secant, face by face)
            state[m] = v
            h_old = g_old = None
            for _ in range(60):
                gv = _g(state)
                rest = np.delete(np.abs(gv) / state, m)
                if rest.size == 0 or np.max(rest) < tol:
                    break
                step_rest = 0.7 * gv
                if h_old is not None:
                    dh = state - h_old
                    slope = np.divide(gv - g_old, dh, out=np.full(len(gv), -1.0), where=np.abs(dh) > 1e-9 * state)
                    step_rest = np.where(slope < -0.1, -gv / np.minimum(slope, -0.1), step_rest)
                step_rest = np.clip(step_rest, -0.2 * state, 0.2 * state)
                step_rest[m] = 0.0
                h_old, g_old = state.copy(), gv
                state[:] = state + step_rest
            return float(gv[m])

        def _hottest(m, v_lo, v_hi, n):
            vs, gs = [], []
            for v in np.linspace(v_lo, v_hi, n):
                vs.append(v)
                gs.append(_g_face(v, m, 1e-5))
                a, b = None, None
                if len(gs) > 1 and gs[-2] > 0.0 >= gs[-1]:
                    a, b = vs[-2], vs[-1]
                elif len(gs) > 2 and gs[-3] > gs[-2] <= gs[-1] and gs[-2] < 0.05 * vs[-2]:
                    # dip toward zero between scan points: does its bottom get below zero?
                    dip = minimize_scalar(_g_face, bounds=(vs[-3], vs[-1]), args=(m, 1e-6),
                                          method="bounded", options=dict(xatol=1e-5 * vs[-2]))
                    if dip.fun <= 0.0:
                        a, b = vs[-3], float(dip.x)
                if a is not None and _g_face(a, m) > 0.0 >= _g_face(b, m):
                    _g_face(brentq(_g_face, a, b, args=(m,), xtol=1e-9 * b, rtol=1e-12), m)
                    if np.max(np.abs(_g(state)) / state) < 10 * tol_h:     # all faces, not just m
                        return True
            return False

        def _means():
            return np.array([float(np.sum(wet_A[f] * T_wet[f]) / np.sum(wet_A[f])) for f in faces])

        if h_l_err >= tol_h:
            m = int(np.argmax(np.abs(g) / hv))
            if _hottest(m, 0.5 * hv[m], 2.0 * hv[m], 61):
                hv = state.copy()
            else:
                state[:] = hv
                _g(state)
        rise = np.arange(2.0, 122.0, 3.0)                # K, how far above today's face temperature to look
        for _ in range(3):
            T_f, moved = _means(), False
            for m in range(len(faces)):
                # Screen, no extra solves: lowering one face's h can't raise its heat flux,
                # so a hotter solution at T needs h_l(T) (T - T_l) back down to today's
                # value. The 0.1 leaves room for the other faces shifting a little.
                h_hot = np.array([float(h_l(T_f[m] + d)) for d in rise])
                over = h_hot * (T_f[m] + rise - T_l) / (hv[m] * (T_f[m] - T_l)) - 1.0
                if not np.any(over < 0.1 * rise / (T_f[m] - T_l)):
                    continue
                state[:] = hv
                if _hottest(m, 0.95 * min(float(np.min(h_hot)), hv[m]), 1.001 * hv[m], 31):
                    moved = state[m] < hv[m] * (1.0 - 1e-5)
                    hv = state.copy()
                if moved:
                    break                                # the other faces shifted: screen them again
            if not moved:
                break
        g = _g(hv)
        h_l_err = float(np.max(np.abs(g) / hv))

    # Final exact fluxes and wall statistics
    hg_fin = np.asarray(h_g_fn(T_hot), dtype=float)
    Q_hot = float(np.sum(hot_A * hg_fin * (T_r - T_hot)))
    q_wet_faces = wet_A * wet_h * (T_wet - T_l)
    Q_flr = float(np.sum(q_wet_faces[:n_flr]))
    Q_side = float(np.sum(q_wet_faces[n_flr:n_flr + n_side]))
    Q_roof = float(np.sum(q_wet_faces[n_flr + n_side:]))
    Q_wet = Q_flr + Q_side + Q_roof
    q_bal = abs(Q_hot - Q_wet) / max(abs(Q_hot), 1e-30)

    T_flr = T_wet[:n_flr]
    T_side = T_wet[n_flr:n_flr + n_side]
    T_roof = T_wet[n_flr + n_side:]

    T_flr_avg = float(np.sum(flr_A * T_flr) / np.sum(flr_A))
    T_side_avg = float(np.sum(side_A * T_side) / np.sum(side_A)) if n_side > 0 else float("nan")
    T_roof_avg = float(np.sum(roof_A * T_roof) / np.sum(roof_A)) if len(roof_A) > 0 else float("nan")
    T_wet_avg = float(np.sum(wet_A * T_wet) / np.sum(wet_A))

    T_top = _inv_theta(k_w, Theta[mesh["top_cells"]])
    T_jacket_max = float(np.max(T_top))

    A_hot_tot = float(np.sum(hot_A))
    T_wg_ch = float(T_hot[0])
    T_wg_rib = float(T_hot[-1])
    T_wg_avg = float(np.sum(hot_A * T_hot) / A_hot_tot)
    T_wg_max = float(np.max(T_hot))
    h_g_avg = float(np.sum(hot_A * hg_fin) / A_hot_tot)

    return Conduction2DResult(
        T_wg_ch=T_wg_ch,
        T_wg_rib=T_wg_rib,
        T_wg_avg=T_wg_avg,
        T_wg_max=T_wg_max,
        dT_rib=T_wg_rib - T_wg_ch,
        T_wl_max=float(np.max(T_wet)),
        T_wl_floor_avg=T_flr_avg,
        T_wl_side_avg=T_side_avg,
        T_wl_roof_avg=T_roof_avg,
        T_wl_wet_avg=T_wet_avg,
        T_jacket_max=T_jacket_max,
        q_hot_avg=Q_hot / A_hot_tot,
        Q_hot=Q_hot,
        Q_wet=Q_wet,
        q_balance_err=q_bal,
        frac_floor=Q_flr / Q_wet if Q_wet != 0 else float("nan"),
        frac_side=Q_side / Q_wet if Q_wet != 0 else float("nan"),
        frac_roof=Q_roof / Q_wet if Q_wet != 0 else float("nan"),
        h_g_avg=h_g_avg,
        h_l_avg=float(np.sum(wet_A * wet_h) / wet_A_tot),
        h_floor=float(wet_h[0]),
        h_side=float(wet_h[n_flr]) if n_side > 0 else float("nan"),
        h_roof=float(wet_h[-1]) if n_roof > 0 else float("nan"),
        h_l_err=h_l_err,
        n_iter=n_iter,
        n_cells=n_cells,
        T_faces=(T_hot, T_wet),
    )
