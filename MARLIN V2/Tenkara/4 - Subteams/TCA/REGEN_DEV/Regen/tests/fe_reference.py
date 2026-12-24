"""
Second, independent solver for the 2D channel cross-section, used only by
test_conduction_2d.py to check heat_transfer/conduction_2d.py.

Shares nothing with it but the inputs: bilinear finite elements in T (not finite
volumes in the Kirchhoff variable), its own mesh, plain fixed-point iteration.
wedge=True solves the true sector (arcs at r, r+t_w, r+t_w+h; parallel channel
sides) instead of the flat section conduction_2d.py assumes.
"""
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import spsolve


def _graded(a, b, n, beta, fine_end):
    s = (np.exp(beta * np.linspace(0, 1, n + 1)) - 1) / (np.exp(beta) - 1)
    return a + (b - a) * (1 - s[::-1] if fine_end == "b" else s)


def solve(r, t_w, w, h, t_jacket, N, pitch, T_r, h_g_fn, T_l, h_faces, k_w, wedge=False, n=1):
    """h_faces = (floor, side, roof) W/m2K. Returns T_ch, T_rib, T_wl_max (K) and Q_hot (W/m, half section)."""
    n_ch, n_rib, n_w, n_h, n_j = 20 * n, 20 * n, 20 * n, 28 * n, 10 * n
    xi = np.r_[_graded(0, 1, n_ch, 3, "b"), 1 + _graded(0, 1, n_rib, 3, "a")[1:]]
    z = np.r_[_graded(0, t_w, n_w, 2.5, "b"), _graded(t_w, t_w + h, n_h, 3, "a")[1:],
              _graded(t_w + h, t_w + h + t_jacket, n_j, 2, "a")[1:]]
    X, Z = np.meshgrid(xi, z, indexing="ij")
    if wedge:
        rho = r + Z
        a0 = np.arcsin(w / 2 / rho)
        th = np.where(X <= 1, np.arcsin(np.minimum(X, 1) * w / 2 / rho), a0 + (X - 1) * (np.pi / N - a0))
        xy = np.stack([rho * np.sin(th), rho * np.cos(th)], -1)
    else:
        xy = np.stack([np.where(X <= 1, X * w / 2, w / 2 + (X - 1) * (pitch - w) / 2), Z], -1)

    # nodes and elements, channel cut out
    I, J = X.shape
    idx = np.arange(I * J).reshape(I, J)
    solid = np.ones((I - 1, J - 1), bool)
    solid[:n_ch, n_w:n_w + n_h] = False
    i, j = np.nonzero(solid)
    el = np.stack([idx[i, j], idx[i + 1, j], idx[i + 1, j + 1], idx[i, j + 1]], 1)
    used = np.unique(el)
    new = -np.ones(I * J, int)
    new[used] = np.arange(len(used))
    el, xy, nn = new[el], xy.reshape(-1, 2)[used], len(used)

    # 2x2 Gauss points
    g = 1 / np.sqrt(3)
    gauss = []
    for a in (-g, g):
        for b in (-g, g):
            Nn = .25 * np.array([(1-a)*(1-b), (1+a)*(1-b), (1+a)*(1+b), (1-a)*(1+b)])
            dN = .25 * np.array([[-(1-b), 1-b, 1+b, -(1+b)], [-(1-a), -(1+a), 1+a, 1-a]])
            Jac = np.einsum("ai,eib->eab", dN, xy[el])
            gauss.append((Nn, np.einsum("eab,bi->eai", np.linalg.inv(Jac), dN), np.abs(np.linalg.det(Jac))))

    seg = lambda p, q: np.stack([new[p], new[q]], 1)
    hot = seg(idx[:-1, 0], idx[1:, 0])
    faces = (seg(idx[:n_ch, n_w], idx[1:n_ch + 1, n_w]),
             seg(idx[n_ch, n_w:n_w + n_h], idx[n_ch, n_w + 1:n_w + n_h + 1]),
             seg(idx[:n_ch, n_w + n_h], idx[1:n_ch + 1, n_w + n_h]))
    wet = np.concatenate(faces)
    h_wet = np.concatenate([np.full(len(f), hf) for f, hf in zip(faces, h_faces)])
    length = lambda s: np.linalg.norm(xy[s[:, 1]] - xy[s[:, 0]], axis=1)
    L_hot, L_wet = length(hot), length(wet)
    rows, cols = np.repeat(el, 4, 1).ravel(), np.tile(el, (1, 4)).ravel()

    k_of = ((lambda t: np.full_like(t, k_w.k_const)) if k_w.k_const is not None
            else (lambda t: np.interp(t, k_w.T_grid, k_w.k_grid)))
    T = np.full(nn, T_l + 250.0)
    for _ in range(300):
        Ke = sum(np.einsum("eai,eaj->eij", B, B) * (k_of(T[el] @ Nn) * W)[:, None, None]
                 for Nn, B, W in gauss)
        R, C, V, F = [rows], [cols], [Ke.ravel()], np.zeros(nn)
        for s in (.5 - g / 2, .5 + g / 2):
            Nv = np.array([1 - s, s])
            for sg, L, hh, T_inf in ((hot, L_hot, h_g_fn(T[hot] @ Nv), T_r), (wet, L_wet, h_wet, T_l)):
                for a in (0, 1):
                    np.add.at(F, sg[:, a], .5 * L * hh * T_inf * Nv[a])
                    for b in (0, 1):
                        R.append(sg[:, a]); C.append(sg[:, b]); V.append(.5 * L * hh * Nv[a] * Nv[b])
        A = csc_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), (nn, nn))
        T_new = spsolve(A, F)
        done = np.abs(T_new - T).max() < 1e-6
        T = T_new
        if done:
            break
    else:
        raise RuntimeError("reference finite-element solve didn't converge")
    T_mid = T[hot].mean(1)
    return dict(T_ch=T[new[idx[0, 0]]], T_rib=T[new[idx[-1, 0]]], T_wl_max=T[wet].max(),
                Q_hot=float(np.sum(L_hot * h_g_fn(T_mid) * (T_r - T_mid))))
