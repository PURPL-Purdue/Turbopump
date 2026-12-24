"""
Wall material thermal conductivity models k_w(T) [W/(m*K)].

Each option in MATERIALS returns a callable WallConductivity instance via
get(name, k_const=None):
    constant   fixed k_w = jacket.k_wall_W_mK (backwards compatible)
    grcop42    LPBF + HIP GRCop-42 (NASA IAC 2019, NTRS 20190033380)
    in718      wrought annealed+aged IN718 (Special Metals Table 5)
    in625      wrought annealed IN625 (Special Metals Table 3, design table)

Tabular materials interpolate piecewise-linearly in T and clamp at the table
endpoints. Exact 1D slab conduction integral int_{T_wl}^{T_wg} k(T) dT = q t_w
is inverted in closed form by WallConductivity.solve_T_wl().
"""
from bisect import bisect_right
import csv
import math
import pathlib

DATA_DIR = pathlib.Path(__file__).resolve().parent / "data"

_TABLES = {
    "grcop42": DATA_DIR / "grcop42_k.csv",
    "in718": DATA_DIR / "in718_k.csv",
    "in625": DATA_DIR / "in625_k.csv",
}

MATERIALS = ("constant", *_TABLES)


class WallConductivity:
    """Picklable callable k_w(T) with exact piecewise-linear Kirchhoff integral."""

    def __init__(self, name, *, k_const=None, T_grid=None, k_grid=None):
        self.name = str(name)
        if k_const is not None:
            k_val = float(k_const)
            if k_val <= 0:
                raise ValueError(f"wall conductivity must be > 0, got {k_val}")
            self.k_const = k_val
            self.T_grid = None
            self.k_grid = None
            self.I_grid = None
            self.T_min = None
            self.T_max = None
        else:
            ts = tuple(float(v) for v in T_grid)
            ks = tuple(float(v) for v in k_grid)
            if len(ts) < 2 or len(ts) != len(ks):
                raise ValueError(f"wall material '{name}' needs >= 2 (T, k) points")
            if any(ts[i + 1] <= ts[i] for i in range(len(ts) - 1)):
                raise ValueError(f"wall material '{name}' T_grid must be strictly increasing")
            if any(k <= 0 for k in ks):
                raise ValueError(f"wall material '{name}' k_grid must be > 0")
            acc = [0.0]
            for i in range(len(ts) - 1):
                acc.append(acc[-1] + 0.5 * (ks[i] + ks[i + 1]) * (ts[i + 1] - ts[i]))
            self.k_const = None
            self.T_grid = ts
            self.k_grid = ks
            self.I_grid = tuple(acc)
            self.T_min = ts[0]
            self.T_max = ts[-1]

    def __call__(self, T):
        if self.k_const is not None:
            return self.k_const
        T = float(T)
        ts, ks = self.T_grid, self.k_grid
        if T <= ts[0]:
            return ks[0]
        if T >= ts[-1]:
            return ks[-1]
        j = bisect_right(ts, T) - 1
        return ks[j] + (ks[j + 1] - ks[j]) * (T - ts[j]) / (ts[j + 1] - ts[j])

    def __float__(self):
        if self.k_const is not None:
            return self.k_const
        raise TypeError(f"WallConductivity('{self.name}') is temperature-dependent; call k_w(T)")

    def integral(self, T):
        """Exact antiderivative K(T) = int_{T_0}^{T} k(tau) dtau (clamped endpoints)."""
        T = float(T)
        if self.k_const is not None:
            return self.k_const * T
        ts, ks, ig = self.T_grid, self.k_grid, self.I_grid
        if T <= ts[0]:
            return ks[0] * (T - ts[0])
        if T >= ts[-1]:
            return ig[-1] + ks[-1] * (T - ts[-1])
        j = bisect_right(ts, T) - 1
        dt = T - ts[j]
        k_t = ks[j] + (ks[j + 1] - ks[j]) * dt / (ts[j + 1] - ts[j])
        return ig[j] + 0.5 * (ks[j] + k_t) * dt

    def inv_integral(self, K):
        """Inverse of integral(T): returns T such that integral(T) == K."""
        K = float(K)
        if self.k_const is not None:
            return K / self.k_const
        ts, ks, ig = self.T_grid, self.k_grid, self.I_grid
        if K <= 0.0:
            return ts[0] + K / ks[0]
        if K >= ig[-1]:
            return ts[-1] + (K - ig[-1]) / ks[-1]
        j = bisect_right(ig, K) - 1
        dK = K - ig[j]
        slope = (ks[j + 1] - ks[j]) / (ts[j + 1] - ts[j])
        disc = max(0.0, ks[j] * ks[j] + 2.0 * slope * dK)
        dt = 2.0 * dK / (ks[j] + math.sqrt(disc))
        return ts[j] + dt

    def solve_T_wl(self, T_wg, q, t_w):
        """Solve int_{T_wl}^{T_wg} k(T) dT = q * t_w for coolant-side wall T_wl [K]."""
        if self.k_const is not None:
            return T_wg - q * t_w / self.k_const
        return self.inv_integral(self.integral(T_wg) - q * t_w)

    def __repr__(self):
        if self.k_const is not None:
            return f"WallConductivity('constant', k_const={self.k_const})"
        return f"WallConductivity({self.name!r}, T=[{self.T_min:.1f}, {self.T_max:.1f}] K)"


def _load_csv(name, path):
    ts, ks = [], []
    with open(path, newline="", encoding="utf-8") as f:
        rows = (ln for ln in f if ln.strip() and not ln.lstrip().startswith("#"))
        for row in csv.DictReader(rows):
            ts.append(float(row["T_K"]))
            ks.append(float(row["k_W_mK"]))
    return WallConductivity(name, T_grid=ts, k_grid=ks)


_CACHE = {}


def get(name, k_const=None):
    """Return the WallConductivity model registered under `name`."""
    if name == "constant":
        if k_const is None:
            raise ValueError("wall_material 'constant' requires k_const (jacket.k_wall_W_mK)")
        return WallConductivity("constant", k_const=k_const)
    if name not in _TABLES:
        raise ValueError(f"Unknown wall_material '{name}'. Available: {', '.join(MATERIALS)}")
    if name not in _CACHE:
        _CACHE[name] = _load_csv(name, _TABLES[name])
    return _CACHE[name]
