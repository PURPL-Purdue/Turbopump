"""
Monte Carlo Uncertainty Quantification (UQ) & sensitivity study on a frozen
regeneratively cooled chamber geometry (Regen_code forward solver).

Nominal baseline values are pulled automatically from regen.yaml (or --config)
and the frozen channel geometry file configured in studies/monte_carlo.yaml.
CEA hot-gas states on the fixed contour A(x)/At are pre-tabulated on a small
(Pc, O/F) grid and interpolated with bicubic splines for speed; use
--verify-cea N to measure exact interpolation error against live CEA calls.

Run:
    python studies/monte_carlo.py
    python studies/monte_carlo.py --samples 1000 --verify-cea 25
    python studies/monte_carlo.py --groups manufacturing test_stand --no-show
    python studies/monte_carlo.py --samples 10000 --workers 12 --no-show
"""
from __future__ import annotations

import argparse
import concurrent.futures
import copy
import csv
import math
import os
import pathlib
import sys
import time
from dataclasses import replace

import numpy as np
import yaml
from scipy.interpolate import RegularGridInterpolator
from scipy.stats import norm, qmc, spearmanr, triang

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from design.run import solve
from engine import cea_interface as ci
from engine import engine_inputs
from heat_transfer.gas_side import recovery_temperature
from jacket import jacket_inputs
from jacket.geometry import channel_geometry, read_channel_geometry
from jacket.march import build_case, march
from util import config as c
from util import provenance as prov

PSI_TO_PA = engine_inputs.PSI_TO_PA
PA_TO_PSI = 1.0 / PSI_TO_PA
PSI_TO_BAR = engine_inputs.PSI_TO_BAR
MM = 1e3


# ============================== CALLABLE WRAPPERS ==========================

class _ScaledHL:
    """
    Picklable coolant HTC wrapper supporting:
      - mult        : baseline correlation / HTD multiplier
      - alpha_rough : fractional rough-Gnielinski HTC credit in [0, 1]
                      h_l = mult * (h_smooth + alpha_rough * (h_rough(eD) - h_smooth))
    """
    __slots__ = ("base", "mult", "alpha_rough")

    def __init__(self, base, mult: float = 1.0, alpha_rough: float = 0.0):
        self.base = base
        self.mult = float(mult)
        self.alpha_rough = float(alpha_rough)

    def __call__(self, T_l, T_wl, mdot_chan, A_c, D_h, fluid, x_in=math.inf, eD=0.0):
        if self.alpha_rough <= 0.0 or eD <= 0.0:
            return self.mult * self.base(T_l, T_wl, mdot_chan, A_c, D_h, fluid, x_in, eD=0.0)
        if self.alpha_rough >= 1.0:
            return self.mult * self.base(T_l, T_wl, mdot_chan, A_c, D_h, fluid, x_in, eD=eD)
        h_s = self.base(T_l, T_wl, mdot_chan, A_c, D_h, fluid, x_in, eD=0.0)
        h_r = self.base(T_l, T_wl, mdot_chan, A_c, D_h, fluid, x_in, eD=eD)
        return self.mult * (h_s + self.alpha_rough * (h_r - h_s))


class _ScaledFluid:
    """
    Lightweight proxy around a coolant property module (e.g., ipa_gemini)
    applying per-property uncertainty multipliers without modifying the module.

    Viscosity supports both a uniform multiplier (mu_scale) and a split
    cold/hot multiplier matching ipa_gemini's 390-430 K DIPPR->Chung blend:
      - T <= 390 K : mu_cold_scale  (tight, validated liquid regime)
      - T >= 430 K : mu_hot_scale   (wider, extrapolated supercritical Chung regime)
      - 390..430 K : smooth C1 cosine blend between mu_cold_scale and mu_hot_scale
    """
    __slots__ = ("base", "rho_s", "cp_s", "k_s", "mu_s", "mu_cold_s", "mu_hot_s")

    def __init__(self, base, rho_s=1.0, cp_s=1.0, k_s=1.0, mu_s=1.0, mu_cold_s=1.0, mu_hot_s=1.0):
        self.base = base
        self.rho_s = float(rho_s)
        self.cp_s = float(cp_s)
        self.k_s = float(k_s)
        self.mu_s = float(mu_s)
        self.mu_cold_s = float(mu_cold_s)
        self.mu_hot_s = float(mu_hot_s)

    def __getattr__(self, name):
        return getattr(self.base, name)

    def rho(self, T):
        return self.rho_s * self.base.rho(T)

    def cp(self, T):
        return self.cp_s * self.base.cp(T)

    def h(self, T):
        return self.cp_s * self.base.h(T)

    def k(self, T):
        return self.k_s * self.base.k(T)

    def mu(self, T):
        if self.mu_cold_s == self.mu_hot_s:
            m = self.mu_s * self.mu_cold_s
        elif T <= 390.0:
            m = self.mu_s * self.mu_cold_s
        elif T >= 430.0:
            m = self.mu_s * self.mu_hot_s
        else:
            w = 0.5 * (1.0 - math.cos(math.pi * (T - 390.0) / 40.0))
            m = self.mu_s * ((1.0 - w) * self.mu_cold_s + w * self.mu_hot_s)
        return m * self.base.mu(T)


# ============================== CONFIG & SAMPLING ==========================

def load_mc_config(path: pathlib.Path) -> dict:
    with pathlib.Path(path).open("r", encoding="utf-8") as f:
        return yaml.safe_load(f)


def resolve_repo_path(p: str | pathlib.Path) -> pathlib.Path:
    p = pathlib.Path(p)
    return p if p.is_absolute() else (ROOT / p)


def get_yaml_nominal(cfg: dict, target: str):
    """Look up a dotted target like 'jacket.t_w_mm' or 'engine.p0_psi' in cfg."""
    section, _, key = target.partition(".")
    if section in ("jacket", "engine", "chamber", "contour") and key in cfg.get(section, {}):
        return float(cfg[section][key])
    return None


def sample_unit_hypercube(n: int, d: int, sampler: str, seed: int) -> np.ndarray:
    """Return (n, d) array in (0, 1) using Latin Hypercube or pseudo-random."""
    if d == 0:
        return np.empty((n, 0), dtype=float)
    if sampler == "lhs":
        eng = qmc.LatinHypercube(d=d, seed=seed)
        return eng.random(n=n)
    if sampler == "random":
        rng = np.random.default_rng(seed)
        return rng.random((n, d))
    raise ValueError(f"Unknown sampler {sampler!r}; expected 'lhs' or 'random'")


def invert_distribution(u: np.ndarray, spec: dict) -> np.ndarray:
    """Map uniform quantiles u in (0, 1) to raw draws according to variable spec."""
    # Guard endpoints against +-inf for unbounded distributions
    u = np.clip(u, 1e-9, 1.0 - 1e-9)
    dist = str(spec["dist"]).lower()

    if dist == "normal":
        default_mean = 1.0 if spec.get("mode") == "scale" else 0.0
        mean = float(spec.get("mean", default_mean))
        if "plus_minus_3sigma" in spec:
            std = float(spec["plus_minus_3sigma"]) / 3.0
        elif "std" in spec:
            std = float(spec["std"])
        else:
            raise ValueError(f"Normal variable {spec.get('label')} needs 'std' or 'plus_minus_3sigma'")
        draws = norm.ppf(u, loc=mean, scale=std)

    elif dist == "uniform":
        lo, hi = float(spec["low"]), float(spec["high"])
        if hi <= lo:
            raise ValueError(f"Uniform variable {spec.get('label')}: high ({hi}) <= low ({lo})")
        draws = lo + u * (hi - lo)

    elif dist == "triangular":
        lo = float(spec["low"])
        hi = float(spec["high"])
        mode_val = float(spec["mode_val"])
        if not (lo <= mode_val <= hi) or hi <= lo:
            raise ValueError(f"Triangular variable {spec.get('label')}: need low <= mode_val <= high")
        c_shape = (mode_val - lo) / (hi - lo)
        draws = triang.ppf(u, c=c_shape, loc=lo, scale=(hi - lo))

    elif dist == "lognormal":
        median = float(spec["median"])
        gsd = float(spec["gsd"])  # geometric std dev (> 1)
        if median <= 0 or gsd <= 1.0:
            raise ValueError(f"Lognormal variable {spec.get('label')}: need median > 0, gsd > 1")
        draws = median * np.exp(norm.ppf(u, loc=0.0, scale=math.log(gsd)))

    else:
        raise ValueError(f"Unsupported dist {dist!r} in variable {spec.get('label')}")

    if "clip" in spec and spec["clip"] is not None:
        lo_c, hi_c = float(spec["clip"][0]), float(spec["clip"][1])
        draws = np.clip(draws, lo_c, hi_c)

    return draws


def apply_mode(raw: np.ndarray, mode: str, nominal: float | None, name: str) -> np.ndarray:
    if mode == "absolute":
        return raw
    if nominal is None:
        raise ValueError(
            f"Variable {name!r} uses mode={mode!r} but target has no scalar nominal in regen.yaml; "
            f"use mode='absolute' or target a regen.yaml scalar (or chan.w_mm / chan.h_mm with mode='offset'/'scale')."
        )
    if mode == "offset":
        return nominal + raw
    if mode == "scale":
        return nominal * raw
    raise ValueError(f"Unknown mode {mode!r} for variable {name!r}")


def build_sample_table(
    mc_cfg: dict,
    base_cfg: dict,
    n_samples: int,
    groups: list[str] | None,
    seed: int,
    sampler: str,
):
    """Sample all enabled variables matching `groups` -> (active_vars, values_dict)."""
    all_vars = mc_cfg.get("variables", {})
    active = []
    for name, spec in all_vars.items():
        if not spec.get("enabled", True):
            continue
        if groups is not None and spec.get("group") not in groups:
            continue
        active.append((name, spec))

    U = sample_unit_hypercube(n_samples, len(active), sampler, seed)
    values = {}
    meta = []
    for j, (name, spec) in enumerate(active):
        target = spec["target"]
        mode = spec.get("mode", "absolute")
        raw = invert_distribution(U[:, j], spec)

        # Channel arrays (w, h) are applied station-by-station in the worker;
        # store raw offset/scale directly for them.
        if target in ("chan.w_mm", "chan.h_mm"):
            if mode not in ("offset", "scale"):
                raise ValueError(f"{name}: target {target!r} requires mode 'offset' or 'scale'")
            vals = raw
            nom_disp = 0.0 if mode == "offset" else 1.0
        else:
            nom = get_yaml_nominal(base_cfg, target)
            vals = apply_mode(raw, mode, nom, name)
            nom_disp = nom

        values[name] = vals
        meta.append({
            "name": name,
            "label": spec.get("label", name),
            "target": target,
            "group": spec.get("group", "other"),
            "mode": mode,
            "dist": spec["dist"],
            "nominal": nom_disp,
        })
    return meta, values


# ============================== CEA PRE-TABULATION =========================

def _cea_at_fixed_contour(ei_base, p0_psi: float, of_val: float, area_ratio: np.ndarray, supersonic: np.ndarray):
    """Run live CEA at (p0_psi, of_val) on the fixed chamber area ratios."""
    cfg_pt = copy.copy(ei_base)
    cfg_pt.p0_psi = float(p0_psi)
    cfg_pt.p0_Pa = cfg_pt.p0_psi * PSI_TO_PA
    cfg_pt.p0_bar = cfg_pt.p0_psi * PSI_TO_BAR
    cfg_pt.OF = float(of_val)

    is_throat = np.isclose(area_ratio, 1.0)
    sub_idx = np.where(~supersonic & ~is_throat)[0]
    sup_idx = np.where(supersonic & ~is_throat)[0]
    m = len(area_ratio)

    sol = ci._solve(cfg_pt, subar=list(area_ratio[sub_idx]), supar=list(area_ratio[sup_idx]))

    cea_idx = np.empty(m, dtype=int)
    cea_idx[is_throat] = 1
    cea_idx[sub_idx] = 2 + np.arange(len(sub_idx))
    cea_idx[sup_idx] = 2 + len(sub_idx) + np.arange(len(sup_idx))

    def pull(arr, scale=1.0):
        return np.asarray(arr[:sol.num_pts], dtype=float)[cea_idx] * scale

    T = pull(sol.T)
    M = pull(sol.Mach)
    gamma = pull(sol.gamma_s)
    mu = pull(sol.viscosity, 1e-4)
    Pr = pull(sol.Pr_fr)
    T_r = recovery_temperature(T, M, gamma, Pr)
    omega = float(np.polyfit(np.log(T), np.log(mu), 1)[0])

    return {
        "c_star_ideal": float(sol.c_star[1]),
        "T0": float(sol.T[0]),
        "mu0": float(sol.viscosity[0] * 1e-4),
        "cp0": float(sol.cp_fr[0] * 1e3),
        "Pr0": float(sol.Pr_fr[0]),
        "omega": omega,
        "T": T,
        "T_r": T_r,
    }


class CEAGrid:
    """Bicubic/cubic interpolator of CEA hot-gas properties on a fixed contour."""

    def __init__(self, p_grid: np.ndarray, of_grid: np.ndarray, data: dict):
        self.p_grid = np.asarray(p_grid, dtype=float)
        self.of_grid = np.asarray(of_grid, dtype=float)
        self.data = data
        self._interp = {}
        self._mode = "2d"
        if len(self.p_grid) == 1 and len(self.of_grid) == 1:
            self._mode = "0d"
            self.method = "exact"
        elif len(self.p_grid) == 1:
            self._mode = "of_only"
            self.method = "cubic" if len(self.of_grid) >= 4 else "linear"
            for k, arr in data.items():
                self._interp[k] = RegularGridInterpolator(
                    (self.of_grid,), arr[0], method=self.method, bounds_error=True
                )
        elif len(self.of_grid) == 1:
            self._mode = "p_only"
            self.method = "cubic" if len(self.p_grid) >= 4 else "linear"
            for k, arr in data.items():
                self._interp[k] = RegularGridInterpolator(
                    (self.p_grid,), arr[:, 0], method=self.method, bounds_error=True
                )
        else:
            self.method = "cubic" if (len(self.p_grid) >= 4 and len(self.of_grid) >= 4) else "linear"
            for k, arr in data.items():
                self._interp[k] = RegularGridInterpolator(
                    (self.p_grid, self.of_grid), arr, method=self.method, bounds_error=True
                )

    @classmethod
    def build(
        cls,
        ei_base,
        area_ratio: np.ndarray,
        supersonic: np.ndarray,
        p_bounds: tuple[float, float],
        of_bounds: tuple[float, float],
        n_pc: int = 5,
        n_of: int = 9,
        pad_frac: float = 0.05,
    ) -> "CEAGrid":
        p_lo, p_hi = p_bounds
        of_lo, of_hi = of_bounds
        if p_hi - p_lo < 1e-6:
            p_grid = np.array([p_lo], dtype=float)
        else:
            dp = pad_frac * (p_hi - p_lo)
            p_grid = np.linspace(max(10.0, p_lo - dp), p_hi + dp, max(4, n_pc))

        if of_hi - of_lo < 1e-6:
            of_grid = np.array([of_lo], dtype=float)
        else:
            dof = pad_frac * (of_hi - of_lo)
            of_grid = np.linspace(max(0.2, of_lo - dof), of_hi + dof, max(4, n_of))

        m = len(area_ratio)
        np_n, nof_n = len(p_grid), len(of_grid)
        data = {
            "c_star_ideal": np.empty((np_n, nof_n)),
            "T0": np.empty((np_n, nof_n)),
            "mu0": np.empty((np_n, nof_n)),
            "cp0": np.empty((np_n, nof_n)),
            "Pr0": np.empty((np_n, nof_n)),
            "omega": np.empty((np_n, nof_n)),
            "T": np.empty((np_n, nof_n, m)),
            "T_r": np.empty((np_n, nof_n, m)),
        }
        for ip, p in enumerate(p_grid):
            for io, ofv in enumerate(of_grid):
                pt = _cea_at_fixed_contour(ei_base, p, ofv, area_ratio, supersonic)
                for k in data:
                    data[k][ip, io] = pt[k]
        return cls(p_grid, of_grid, data)

    def eval(self, p0_psi: float, of_val: float) -> dict:
        if self._mode == "0d":
            return {k: (float(v[0, 0]) if v.ndim == 2 else np.asarray(v[0, 0], dtype=float))
                    for k, v in self.data.items()}
        if self._mode == "of_only":
            pt = np.array([[of_val]], dtype=float)
        elif self._mode == "p_only":
            pt = np.array([[p0_psi]], dtype=float)
        else:
            pt = np.array([[p0_psi, of_val]], dtype=float)
        out = {}
        for k, fn in self._interp.items():
            val = fn(pt)[0]
            out[k] = float(val) if np.ndim(val) == 0 else np.asarray(val, dtype=float)
        return out


# ============================== WORKER STATE & TRIAL =======================

_WORKER_CTX: dict = {}


def _init_worker(ctx: dict):
    global _WORKER_CTX
    _WORKER_CTX = dict(ctx)
    _WORKER_CTX["ei_nom"] = engine_inputs.from_config(ctx["base_cfg"])
    _WORKER_CTX["jk_nom"] = jacket_inputs.from_config(ctx["base_cfg"]).JACKET
    # Reconstruct interpolators locally from raw arrays (clean & fast across Windows spawn)
    if ctx["cea_grid_raw"] is not None:
        p_g, of_g, data = ctx["cea_grid_raw"]
        _WORKER_CTX["cea_grid"] = CEAGrid(p_g, of_g, data)
    else:
        _WORKER_CTX["cea_grid"] = None


def _run_trial_batch(batch_indices_and_rows):
    """Run a chunk of trials inside one worker process."""
    ctx = _WORKER_CTX
    x = ctx["x"]
    r = ctx["r"]
    At = ctx["At"]
    i_throat = ctx["i_throat"]
    N = ctx["N"]
    w_nom = ctx["w_nom"]
    h_nom = ctx["h_nom"]
    ei_nom = ctx["ei_nom"]
    jk_nom = ctx["jk_nom"]
    gas_nom = ctx["gas_nom"]
    cea_grid = ctx["cea_grid"]
    scale_T_cstar = ctx["scale_T_with_cstar_eff"]
    meta = ctx["meta"]

    fluid = jk_nom.fluid
    base_hl = jk_nom.hl
    p_min_MPa = getattr(fluid, "P_MIN_MPA", None)
    p_max_MPa = getattr(fluid, "P_MAX_MPA", None)

    results = []
    for idx, row in batch_indices_and_rows:
        # Start from nominal values pulled from regen.yaml
        p0_psi = float(ei_nom.p0_psi)
        of_val = float(ei_nom.OF)
        c_star_eff = float(ei_nom.c_star_eff)

        t_w = float(jk_nom.t_w)
        k_w = float(jk_nom.k_w)
        p_l_in = float(jk_nom.p_l_in)
        T_l_in = float(jk_nom.T_l_in)
        eps_rough = float(jk_nom.eps_rough)
        hg_margin = float(jk_nom.hg_margin)

        w = w_nom.copy()
        h = h_nom.copy()
        maldist = 1.0
        hl_mult = 1.0
        alpha_rough = 1.0 if jk_nom.rough_gnielinski else 0.0
        dp_manifold_psi = 0.0
        rho_s = 1.0
        cp_s = 1.0
        k_s = 1.0
        mu_s = 1.0
        mu_cold_s = 1.0
        mu_hot_s = 1.0

        # Apply sampled perturbations
        for j, m_info in enumerate(meta):
            val = float(row[j])
            target = m_info["target"]
            mode = m_info["mode"]

            if target == "jacket.t_w_mm":
                t_w = val * 1e-3
            elif target == "jacket.k_wall_W_mK":
                k_w = val
            elif target == "jacket.p_l_in_psi":
                p_l_in = val * PSI_TO_PA
            elif target == "jacket.T_l_in_K":
                T_l_in = val
            elif target == "jacket.eps_rough_mm":
                eps_rough = max(0.0, val * 1e-3)
            elif target == "jacket.hg_margin":
                hg_margin = val
            elif target == "engine.p0_psi":
                p0_psi = val
            elif target == "engine.OF":
                of_val = val
            elif target == "engine.c_star_eff":
                c_star_eff = val
            elif target == "chan.w_mm":
                w = (w + val * 1e-3) if mode == "offset" else (w * val)
            elif target == "chan.h_mm":
                h = (h + val * 1e-3) if mode == "offset" else (h * val)
            elif target == "flow.maldistribution":
                maldist = val
            elif target == "model.hl_mult":
                hl_mult = val
            elif target == "model.rough_htc_credit":
                alpha_rough = min(max(val, 0.0), 1.0)
            elif target == "coolant.rho_scale":
                rho_s = val
            elif target == "coolant.cp_scale":
                cp_s = val
            elif target == "coolant.k_scale":
                k_s = val
            elif target == "coolant.mu_scale":
                mu_s = val
            elif target == "coolant.mu_cold_scale":
                mu_cold_s = val
            elif target == "coolant.mu_hot_scale":
                mu_hot_s = val
            elif target == "post.dp_manifold_psi":
                dp_manifold_psi = val
            else:
                raise ValueError(f"Unsupported target {target!r}")

        # Physical guards on channel geometry
        w = np.maximum(w, 0.2e-3)
        h = np.maximum(h, 0.2e-3)
        t_w = max(t_w, 0.2e-3)

        # Hot-gas state on fixed contour
        if cea_grid is not None:
            g = cea_grid.eval(p0_psi, of_val)
            c_star_actual = g["c_star_ideal"] * c_star_eff
            m_dot_tot = (p0_psi * PSI_TO_PA) * At / c_star_actual
            m_dot_fuel = m_dot_tot / (1.0 + of_val)
            t_scale = (c_star_eff / float(ei_nom.c_star_eff)) ** 2 if scale_T_cstar else 1.0
            gas = {
                "r": r,
                "G": m_dot_tot / (math.pi * r**2),
                "T0": g["T0"] * t_scale,
                "mu0": g["mu0"],
                "cp0": g["cp0"],
                "Pr0": g["Pr0"],
                "omega": g["omega"],
                "T": g["T"] * t_scale,
                "T_r": g["T_r"] * t_scale,
            }
        else:
            # Neither Pc nor O/F varied: still allow c_star_eff variation cleanly
            c_star_actual = ctx["c_star_ideal_nom"] * c_star_eff
            m_dot_tot = (p0_psi * PSI_TO_PA) * At / c_star_actual
            m_dot_fuel = m_dot_tot / (1.0 + of_val)
            t_scale = (c_star_eff / float(ei_nom.c_star_eff)) ** 2 if scale_T_cstar else 1.0
            gas = {
                "r": r,
                "G": m_dot_tot / (math.pi * r**2),
                "T0": gas_nom["T0"] * t_scale,
                "mu0": gas_nom["mu0"],
                "cp0": gas_nom["cp0"],
                "Pr0": gas_nom["Pr0"],
                "omega": gas_nom["omega"],
                "T": gas_nom["T"] * t_scale,
                "T_r": gas_nom["T_r"] * t_scale,
            }

        mdot_chan = (m_dot_fuel / N) * maldist

        # Initialize coolant property table at trial inlet pressure (clamped to valid table band if needed)
        p_init_Pa = p_l_in
        p_clamped = False
        if p_min_MPa is not None and p_max_MPa is not None:
            p_MPa = p_l_in * 1e-6
            if p_MPa < p_min_MPa:
                p_init_Pa = p_min_MPa * 1e6
                p_clamped = True
            elif p_MPa > p_max_MPa:
                p_init_Pa = p_max_MPa * 1e6
                p_clamped = True
        fluid.init(p_init_Pa)
        any_prop_scale = any(
            abs(s - 1.0) > 1e-12 for s in (rho_s, cp_s, k_s, mu_s, mu_cold_s, mu_hot_s)
        )
        trial_fluid = (
            _ScaledFluid(fluid, rho_s, cp_s, k_s, mu_s, mu_cold_s, mu_hot_s)
            if any_prop_scale else fluid
        )

        rough_on = alpha_rough > 0.0
        needs_hl_wrap = (abs(hl_mult - 1.0) > 1e-12) or (0.0 < alpha_rough < 1.0)
        hl_fn = _ScaledHL(base_hl, hl_mult, alpha_rough) if needs_hl_wrap else base_hl
        jk = replace(
            jk_nom,
            t_w=t_w,
            k_w=k_w,
            p_l_in=p_l_in,
            T_l_in=T_l_in,
            eps_rough=eps_rough,
            hg_margin=hg_margin,
            rough_gnielinski=rough_on,
            fluid=trial_fluid,
            hl=hl_fn,
        )

        chan = channel_geometry(x, r, N, w, h, t_w)
        out = march(x, r, gas, chan, mdot_chan, jk)

        p_in_psi = p_l_in * PA_TO_PSI
        p_out_chan_psi = float(out["p_l_out"]) * PA_TO_PSI
        dp_chan_psi = p_in_psi - p_out_chan_psi
        dp_total_psi = dp_chan_psi + dp_manifold_psi
        p_out_psi = p_in_psi - dp_total_psi

        results.append((
            idx,
            float(np.nanmax(out["T_wg"])),
            float(np.nanmax(out["T_wl"])),
            float(out["T_wg"][i_throat]),
            float(out["T_wl"][i_throat]),
            float(out["T_l_out"]),
            dp_chan_psi,
            dp_total_psi,
            p_out_psi,
            float(out["q"][i_throat]) * 1e-6,
            float(out["v_l"][i_throat]),
            float(np.nanmin(out["Re_l"])),
            int(p_clamped),
        ))
    return results


# ============================== CEA INTERPOLATION AUDIT ====================

def verify_cea_accuracy(
    cea_grid: CEAGrid,
    ei_nom,
    jk_nom,
    x: np.ndarray,
    r: np.ndarray,
    At: float,
    area_ratio: np.ndarray,
    supersonic: np.ndarray,
    N: int,
    w_nom: np.ndarray,
    h_nom: np.ndarray,
    p_bounds: tuple[float, float],
    of_bounds: tuple[float, float],
    n_check: int,
    seed: int = 999,
) -> dict:
    """Compare bicubic CEA table vs live CEA calls at random interior (Pc, O/F) points."""
    rng = np.random.default_rng(seed)
    ps = rng.uniform(p_bounds[0], p_bounds[1], size=n_check)
    ofs = rng.uniform(of_bounds[0], of_bounds[1], size=n_check)

    jk_nom.fluid.init(jk_nom.p_l_in)
    chan = channel_geometry(x, r, N, w_nom, h_nom, jk_nom.t_w)

    errs = {k: [] for k in ("T0_K", "c_star_pct", "T_r_max_K", "T_wg_max_K", "T_wl_max_K", "p_out_psi")}
    for p, ofv in zip(ps, ofs):
        live = _cea_at_fixed_contour(ei_nom, p, ofv, area_ratio, supersonic)
        interp = cea_grid.eval(p, ofv)

        errs["T0_K"].append(abs(interp["T0"] - live["T0"]))
        errs["c_star_pct"].append(100.0 * abs(interp["c_star_ideal"] - live["c_star_ideal"]) / live["c_star_ideal"])
        errs["T_r_max_K"].append(float(np.max(np.abs(interp["T_r"] - live["T_r"]))))

        def run_from_cea(g):
            c_star_act = g["c_star_ideal"] * float(ei_nom.c_star_eff)
            m_dot = (p * PSI_TO_PA) * At / c_star_act
            mdot_c = (m_dot / (1.0 + ofv)) / N
            gas = {
                "r": r,
                "G": m_dot / (math.pi * r**2),
                "T0": g["T0"], "mu0": g["mu0"], "cp0": g["cp0"],
                "Pr0": g["Pr0"], "omega": g["omega"],
                "T": g["T"], "T_r": g["T_r"],
            }
            return march(x, r, gas, chan, mdot_c, jk_nom)

        out_live = run_from_cea(live)
        out_int = run_from_cea(interp)
        errs["T_wg_max_K"].append(abs(float(np.nanmax(out_int["T_wg"])) - float(np.nanmax(out_live["T_wg"]))))
        errs["T_wl_max_K"].append(abs(float(np.nanmax(out_int["T_wl"])) - float(np.nanmax(out_live["T_wl"]))))
        errs["p_out_psi"].append(abs(float(out_int["p_l_out"]) - float(out_live["p_l_out"])) * PA_TO_PSI)

    summary = {}
    for k, vals in errs.items():
        arr = np.asarray(vals, dtype=float)
        summary[k] = {"max": float(np.max(arr)), "rms": float(np.sqrt(np.mean(arr**2)))}
    return summary


# ============================== PLOTTING & REPORTING =======================

def make_plots(
    out_dir: pathlib.Path,
    meta: list[dict],
    X: np.ndarray,
    Y: dict[str, np.ndarray],
    nom: dict[str, float],
    limits: dict[str, float],
    title_suffix: str,
    show: bool,
):
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # --- 1. Distribution histograms (2x3: Throat vs Global Max + Pressure) ---
    fig, axes = plt.subplots(2, 3, figsize=(15.4, 8.4), dpi=150)
    panels = [
        ("T_wg_th_K", "Throat Hot-Gas Wall Temp  $T_{wg,\\mathrm{th}}$ [K]", limits.get("T_wg_max_K"), "upper", "#d62728"),
        ("T_wl_th_K", "Throat Coolant Wall Temp  $T_{wl,\\mathrm{th}}$ [K]", limits.get("T_wl_max_K"), "upper", "#ff7f0e"),
        ("p_out_psi", "Jacket Outlet Pressure  $p_{out}$ [psi]", limits.get("p_out_min_psi"), "lower", "#1f77b4"),
        ("T_wg_max_K", "Global Max Hot-Gas Wall  $T_{wg,\\max}$ [K]", limits.get("T_wg_max_K"), "upper", "#b91c1c"),
        ("T_wl_max_K", "Global Max Coolant Wall  $T_{wl,\\max}$ [K]", limits.get("T_wl_max_K"), "upper", "#d97706"),
        ("dp_total_psi", "Total Pressure Drop  $\\Delta p_{total}$ [psi]", None, "upper", "#2ca02c"),
    ]

    for ax, (key, xlabel, lim, side, col) in zip(axes.flat, panels):
        arr = Y[key]
        p5, p50, p95, p99 = np.percentile(arr, [5, 50, 95, 99])
        ax.hist(arr, bins=45, color=col, alpha=0.68, edgecolor="white", linewidth=0.4)

        if lim is not None:
            ax.axvline(lim, color="#b91c1c", lw=2.0, ls="-", label=f"Limit = {lim:.0f}")
            lo_x, hi_x = ax.get_xlim()
            if side == "upper" and hi_x > lim:
                ax.axvspan(lim, hi_x, color="#b91c1c", alpha=0.10)
            elif side == "lower" and lo_x < lim:
                ax.axvspan(lo_x, lim, color="#b91c1c", alpha=0.10)
            ax.set_xlim(lo_x, hi_x)

        if key in nom:
            ax.axvline(nom[key], color="black", lw=1.6, ls="--", label=f"Nominal = {nom[key]:.1f}")

        tail_val = p5 if side == "lower" else p95
        tail_lbl = "P05" if side == "lower" else "P95"
        ax.axvline(tail_val, color="#111827", lw=1.3, ls=":", label=f"{tail_lbl} = {tail_val:.1f}")

        if lim is not None:
            pass_pct = 100.0 * float(np.mean(arr <= lim if side == "upper" else arr >= lim))
            subtitle = f"Pass: {pass_pct:.1f}%  |  P50={p50:.1f}  P95={p95:.1f}  P99={p99:.1f}"
            if side == "lower":
                p01 = float(np.percentile(arr, 1))
                subtitle = f"Pass: {pass_pct:.1f}%  |  P50={p50:.1f}  P05={p5:.1f}  P01={p01:.1f}"
        else:
            subtitle = f"Mean={np.mean(arr):.1f}  |  P50={p50:.1f}  P95={p95:.1f}  P99={p99:.1f}"

        ax.set_xlabel(xlabel)
        ax.set_ylabel("Trials")
        ax.set_title(subtitle, fontsize=9.8)
        ax.grid(alpha=0.28)
        ax.legend(fontsize=8.2, loc="best")

    fig.suptitle(f"Regen Chamber Monte Carlo UQ — {title_suffix}", fontsize=12.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    prov.stamp_figure(fig)
    dist_path = out_dir / "mc_distributions.png"
    fig.savefig(dist_path, dpi=150)

    # --- 2. Spearman Rank Sensitivity Tornado (2x2: Throat + Global + Pressure) ---
    group_colors = {
        "manufacturing": "#2563eb",
        "test_stand": "#16a34a",
        "model": "#d97706",
        "coolant_props": "#7c3aed",
        "other": "#6b7280",
    }
    targets = [
        ("T_wg_th_K", "Throat Hot Wall  $T_{wg,\\mathrm{th}}$"),
        ("T_wl_th_K", "Throat Coolant Wall  $T_{wl,\\mathrm{th}}$"),
        ("T_wg_max_K", "Global Max Hot Wall  $T_{wg,\\max}$"),
        ("p_out_psi", "Outlet Pressure  $p_{out}$"),
    ]
    panel_h = max(4.3, 0.31 * len(meta) + 1.0)
    fig2, axes2 = plt.subplots(2, 2, figsize=(14.4, 2 * panel_h), dpi=150)
    labels = [m["label"] for m in meta]
    groups = [m["group"] for m in meta]

    for ax, (ykey, title) in zip(axes2.flat, targets):
        rhos = np.array([spearmanr(X[:, j], Y[ykey]).statistic for j in range(len(meta))], dtype=float)
        rhos = np.nan_to_num(rhos, nan=0.0)
        order = np.argsort(np.abs(rhos))
        ypos = np.arange(len(meta))
        colors = [group_colors.get(groups[i], "#6b7280") for i in order]
        ax.barh(ypos, rhos[order], color=colors, alpha=0.85, height=0.68)
        ax.set_yticks(ypos)
        ax.set_yticklabels([labels[i] for i in order], fontsize=8.4)
        ax.axvline(0.0, color="black", lw=0.9)
        ax.set_xlim(-1.0, 1.0)
        ax.set_xlabel("Spearman rank correlation $\\rho$")
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.grid(axis="x", alpha=0.3)

    from matplotlib.patches import Patch
    handles = [Patch(facecolor=col, label=g.replace("_", " ").title())
               for g, col in group_colors.items() if g in set(groups)]
    fig2.legend(handles=handles, loc="upper center", ncol=len(handles),
                frameon=False, bbox_to_anchor=(0.5, 0.962), fontsize=9.2)
    fig2.suptitle(f"Sensitivity Tornado (Spearman Rank Correlation) — {title_suffix}",
                  fontsize=12.5, fontweight="bold", y=0.99)
    fig2.tight_layout(rect=(0, 0.02, 1, 0.94))
    prov.stamp_figure(fig2)
    torn_path = out_dir / "mc_sensitivity_tornado.png"
    fig2.savefig(torn_path, dpi=150)

    if show:
        plt.show()
    else:
        plt.close(fig)
        plt.close(fig2)
    return dist_path, torn_path


def format_report(
    meta: list[dict],
    X: np.ndarray,
    Y: dict[str, np.ndarray],
    nom: dict[str, float],
    limits: dict[str, float],
    info: dict,
    cea_audit: dict | None,
) -> str:
    n = len(Y["T_wg_max_K"])
    lines = []
    lines.append("=" * 78)
    lines.append(f"REGEN MONTE CARLO UQ SUMMARY  (N = {n:,} {info['sampler'].upper()} trials, {info['elapsed_s']:.1f} s, {info['workers']} workers)")
    lines.append(f"Baseline config : {info['config_file']}  (O/F={info['OF']}, Pc={info['p0_psi']} psi, {info['N_ch']} ch)")
    lines.append(f"Geometry source : {info['geometry_source']}")
    lines.append(f"Active groups   : {', '.join(info['groups'])}  ({len(meta)} uncertain variables)")
    if info["n_p_clamped"] > 0:
        lines.append(f"Note            : {info['n_p_clamped']} trials clamped ipa_gemini table init to [5.0, 6.0] MPa")
    lines.append("=" * 78)

    if cea_audit is not None:
        lines.append("\n--- CEA Pre-Tabulated Bicubic Interpolation Verification (vs Live CEA) ---")
        lines.append(f"  Grid: {info['cea_grid_shape']} ({info['cea_method']}), checked against {info['n_cea_verify']} random interior points:")
        for k, d in cea_audit.items():
            lines.append(f"    {k:14s}:  max = {d['max']:.5f}   rms = {d['rms']:.5f}")

    lines.append("\n--- Output Distributions ---")
    hdr = f"  {'Metric':22s} {'Nominal':>8s} {'Mean':>8s} {'Std':>7s} {'P05':>8s} {'P50':>8s} {'P95':>8s} {'P99':>8s}"
    lines.append(hdr)
    lines.append("  " + "-" * (len(hdr) - 2))
    metrics = [
        ("T_wg_th_K", "Throat T_wg [K]"),
        ("T_wl_th_K", "Throat T_wl [K]"),
        ("T_wg_max_K", "Global Max T_wg [K]"),
        ("T_wl_max_K", "Global Max T_wl [K]"),
        ("T_l_out_K", "Coolant T_out [K]"),
        ("dp_chan_psi", "Channel dp [psi]"),
        ("dp_total_psi", "Total dp [psi]"),
        ("p_out_psi", "Outlet p_out [psi]"),
        ("q_th_MW_m2", "Throat q [MW/m2]"),
        ("v_th_m_s", "Throat v_l [m/s]"),
    ]
    for k, label in metrics:
        a = Y[k]
        p5, p50, p95, p99 = np.percentile(a, [5, 50, 95, 99])
        nv = nom.get(k, float("nan"))
        lines.append(f"  {label:22s} {nv:8.1f} {np.mean(a):8.1f} {np.std(a):7.1f} {p5:8.1f} {p50:8.1f} {p95:8.1f} {p99:8.1f}")

    # Pass rates (Throat vs Global)
    lines.append("\n--- Redline Pass Rates (Under Assumed Prior Distributions) ---")
    p_twg_th = Y["T_wg_th_K"] <= limits["T_wg_max_K"]
    p_twl_th = Y["T_wl_th_K"] <= limits["T_wl_max_K"]
    p_twg = Y["T_wg_max_K"] <= limits["T_wg_max_K"]
    p_twl = Y["T_wl_max_K"] <= limits["T_wl_max_K"]
    p_pout = Y["p_out_psi"] >= limits["p_out_min_psi"]
    p_rec = Y["p_out_psi"] >= limits.get("p_out_rec_psi", 725.0)
    p_throat_all = p_twg_th & p_twl_th & p_pout
    p_all = p_twg & p_twl & p_pout
    lines.append("  [Throat + Pressure]")
    lines.append(f"    Throat T_wg <= {limits['T_wg_max_K']:.0f} K     : {100*np.mean(p_twg_th):6.2f}%  ({int(np.sum(~p_twg_th)):,} failures)")
    lines.append(f"    Throat T_wl <= {limits['T_wl_max_K']:.0f} K     : {100*np.mean(p_twl_th):6.2f}%  ({int(np.sum(~p_twl_th)):,} failures)")
    lines.append(f"    p_out       >= {limits['p_out_min_psi']:.0f} psi   : {100*np.mean(p_pout):6.2f}%  ({int(np.sum(~p_pout)):,} failures)")
    lines.append(f"    THROAT + P_OUT PASS      : {100*np.mean(p_throat_all):6.2f}%  ({int(np.sum(~p_throat_all)):,} failures)")
    lines.append("  [Global Chamber (includes cold-inlet nozzle-exit transition)]")
    lines.append(f"    Global T_wg <= {limits['T_wg_max_K']:.0f} K     : {100*np.mean(p_twg):6.2f}%  ({int(np.sum(~p_twg)):,} failures)")
    lines.append(f"    Global T_wl <= {limits['T_wl_max_K']:.0f} K     : {100*np.mean(p_twl):6.2f}%  ({int(np.sum(~p_twl)):,} failures)")
    lines.append(f"    p_out       >= {limits.get('p_out_rec_psi', 725.0):.0f} psi   : {100*np.mean(p_rec):6.2f}%  ({int(np.sum(~p_rec)):,} below rec)")
    lines.append(f"    ALL GLOBAL LIMITS PASS   : {100*np.mean(p_all):6.2f}%  ({int(np.sum(~p_all)):,} failures)")

    # Top sensitivity drivers
    lines.append("\n--- Top Sensitivity Drivers (Spearman Rank Correlation rho) ---")
    lines.append(f"  {'Variable':32s} {'Group':14s} {'rho(Th_wg)':>10s} {'rho(Th_wl)':>10s} {'rho(Mx_wg)':>10s} {'rho(p_out)':>10s}")
    lines.append("  " + "-" * 91)
    rows = []
    for j, m in enumerate(meta):
        r_th_wg = float(np.nan_to_num(spearmanr(X[:, j], Y["T_wg_th_K"]).statistic))
        r_th_wl = float(np.nan_to_num(spearmanr(X[:, j], Y["T_wl_th_K"]).statistic))
        r_mx_wg = float(np.nan_to_num(spearmanr(X[:, j], Y["T_wg_max_K"]).statistic))
        r_po = float(np.nan_to_num(spearmanr(X[:, j], Y["p_out_psi"]).statistic))
        rows.append((max(abs(r_th_wg), abs(r_th_wl), abs(r_mx_wg), abs(r_po)), m["label"], m["group"], r_th_wg, r_th_wl, r_mx_wg, r_po))
    for _, lbl, grp, r_th_wg, r_th_wl, r_mx_wg, r_po in sorted(rows, reverse=True):
        lines.append(f"  {lbl:32s} {grp:14s} {r_th_wg:+10.3f} {r_th_wl:+10.3f} {r_mx_wg:+10.3f} {r_po:+10.3f}")

    return "\n".join(lines)


# ============================== MAIN =======================================

def main():
    ap = argparse.ArgumentParser(description="Regen 1D Monte Carlo UQ & Sensitivity Study")
    ap.add_argument("--mc-config", default=str(ROOT / "studies" / "monte_carlo.yaml"),
                    help="Path to Monte Carlo YAML config")
    ap.add_argument("--config", default=None, help="Override baseline regen.yaml / case.yaml")
    ap.add_argument("--geometry", default=None, help="Override frozen channel_geometry.csv (or 'auto')")
    ap.add_argument("--samples", type=int, default=None, help="Override sample count")
    ap.add_argument("--groups", nargs="+", default=None,
                    help="Subset of variable groups to enable (e.g. manufacturing test_stand)")
    ap.add_argument("--workers", default=None, help="Worker processes (int or 'auto')")
    ap.add_argument("--seed", type=int, default=None, help="Random seed")
    ap.add_argument("--verify-cea", type=int, default=0,
                    help="Verify CEA table against N live CEA solves before running")
    ap.add_argument("--out-dir", default=None, help="Output directory")
    ap.add_argument("--no-show", action="store_true", help="Save PNGs without opening GUI windows")
    args = ap.parse_args()

    mc_cfg = load_mc_config(pathlib.Path(args.mc_config))
    run_cfg = mc_cfg.get("run", {})
    base_spec = mc_cfg.get("baseline", {})
    cea_spec = mc_cfg.get("cea_table", {})
    limits = mc_cfg.get("limits", {"T_wg_max_K": 850.0, "T_wl_max_K": 750.0, "p_out_min_psi": 691.0})

    n_samples = args.samples or int(run_cfg.get("samples", 2000))
    sampler = str(run_cfg.get("sampler", "lhs")).lower()
    seed = args.seed if args.seed is not None else int(run_cfg.get("seed", 42))
    workers_raw = args.workers if args.workers is not None else run_cfg.get("workers", "auto")
    workers = (os.cpu_count() or 4) if str(workers_raw).lower() == "auto" else max(1, int(workers_raw))
    workers = min(workers, n_samples)

    cfg_path = resolve_repo_path(args.config or base_spec.get("config_file", "regen.yaml"))
    base_cfg, _, _ = c.load(cfg_path)

    out_dir = resolve_repo_path(args.out_dir or run_cfg.get("out_dir", "output/monte_carlo"))
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Build nominal baseline contour & frozen channel geometry
    ei_nom = engine_inputs.from_config(base_cfg)
    ji_nom = jacket_inputs.from_config(base_cfg)
    jk_nom = ji_nom.JACKET
    eng_nom, x, r, dims, gas_nom = build_case(ei_nom, jk_nom, ji_nom.m_stations)
    i_throat = int(np.argmin(np.abs(x - dims["x_t"])))
    At = float(eng_nom["At"])
    area_ratio = (r / eng_nom["Rt"]) ** 2
    supersonic = x > dims["x_t"]
    c_star_ideal_nom = float(eng_nom["c_star"]) / float(ei_nom.c_star_eff)

    geom_arg = args.geometry if args.geometry is not None else base_spec.get("geometry_file")
    if geom_arg is None or str(geom_arg).lower() == "auto":
        res_nom_sized = solve(base_cfg, "channel")
        N, w_nom, h_nom = res_nom_sized.N, res_nom_sized.chan["w"].copy(), res_nom_sized.chan["h"].copy()
        geom_source = "auto (sized once via channel_solver)"
    else:
        geom_path = resolve_repo_path(geom_arg)
        N, w_nom, h_nom = read_channel_geometry(geom_path, x, r)
        geom_source = str(geom_arg)

    # Nominal forward run (for reference lines on plots)
    jk_nom.fluid.init(jk_nom.p_l_in)
    chan_nom = channel_geometry(x, r, N, w_nom, h_nom, jk_nom.t_w)
    out_nom = march(x, r, gas_nom, chan_nom, eng_nom["m_dot_fuel"] / N, jk_nom)
    dp_man_nom = 0.0
    for spec in mc_cfg.get("variables", {}).values():
        if spec.get("enabled", True) and spec.get("target") == "post.dp_manifold_psi":
            if args.groups is None or spec.get("group") in args.groups:
                if spec["dist"] == "uniform":
                    dp_man_nom = 0.5 * (float(spec["low"]) + float(spec["high"]))
                elif spec["dist"] == "triangular":
                    dp_man_nom = float(spec["mode_val"])
                elif spec["dist"] == "normal":
                    dp_man_nom = float(spec.get("mean", 0.0))

    p_in_nom_psi = jk_nom.p_l_in * PA_TO_PSI
    dp_chan_nom = p_in_nom_psi - float(out_nom["p_l_out"]) * PA_TO_PSI
    nom_metrics = {
        "T_wg_max_K": float(np.nanmax(out_nom["T_wg"])),
        "T_wl_max_K": float(np.nanmax(out_nom["T_wl"])),
        "T_wg_th_K": float(out_nom["T_wg"][i_throat]),
        "T_wl_th_K": float(out_nom["T_wl"][i_throat]),
        "T_l_out_K": float(out_nom["T_l_out"]),
        "dp_chan_psi": dp_chan_nom,
        "dp_total_psi": dp_chan_nom + dp_man_nom,
        "p_out_psi": p_in_nom_psi - (dp_chan_nom + dp_man_nom),
        "q_th_MW_m2": float(out_nom["q"][i_throat]) * 1e-6,
        "v_th_m_s": float(out_nom["v_l"][i_throat]),
    }

    # 2. Draw all samples
    meta, val_dict = build_sample_table(mc_cfg, base_cfg, n_samples, args.groups, seed, sampler)
    X = np.column_stack([val_dict[m["name"]] for m in meta]) if meta else np.empty((n_samples, 0))
    active_groups = sorted({m["group"] for m in meta})

    # 3. Pre-tabulate CEA over sampled (Pc, O/F) range if either varies
    p_vals = next((val_dict[m["name"]] for m in meta if m["target"] == "engine.p0_psi"), None)
    of_vals = next((val_dict[m["name"]] for m in meta if m["target"] == "engine.OF"), None)

    cea_grid = None
    cea_grid_raw = None
    cea_audit = None
    if p_vals is not None or of_vals is not None:
        t0_cea = time.perf_counter()
        p_bounds = (float(np.min(p_vals)), float(np.max(p_vals))) if p_vals is not None else (ei_nom.p0_psi, ei_nom.p0_psi)
        of_bounds = (float(np.min(of_vals)), float(np.max(of_vals))) if of_vals is not None else (ei_nom.OF, ei_nom.OF)
        cea_grid = CEAGrid.build(
            ei_nom, area_ratio, supersonic, p_bounds, of_bounds,
            n_pc=int(cea_spec.get("n_pc", 5)),
            n_of=int(cea_spec.get("n_of", 9)),
            pad_frac=float(cea_spec.get("pad_frac", 0.05)),
        )
        cea_grid_raw = (cea_grid.p_grid, cea_grid.of_grid, cea_grid.data)
        print(f"Pre-tabulated CEA grid {cea_grid.p_grid.size}x{cea_grid.of_grid.size} "
              f"({cea_grid.method}) in {time.perf_counter() - t0_cea:.2f} s")

        if args.verify_cea > 0:
            t0_v = time.perf_counter()
            cea_audit = verify_cea_accuracy(
                cea_grid, ei_nom, jk_nom, x, r, At, area_ratio, supersonic,
                N, w_nom, h_nom, p_bounds, of_bounds, args.verify_cea,
            )
            print(f"Verified CEA interpolation on {args.verify_cea} live points in {time.perf_counter() - t0_v:.2f} s")

    # 4. Run Monte Carlo in parallel across CPU workers
    ctx = {
        "x": x, "r": r, "At": At, "i_throat": i_throat,
        "N": N, "w_nom": w_nom, "h_nom": h_nom,
        "base_cfg": base_cfg, "gas_nom": gas_nom,
        "c_star_ideal_nom": c_star_ideal_nom,
        "cea_grid_raw": cea_grid_raw,
        "scale_T_with_cstar_eff": bool(cea_spec.get("scale_T_with_cstar_eff", True)),
        "meta": meta,
    }

    t0 = time.perf_counter()
    indexed_rows = [(i, X[i]) for i in range(n_samples)]
    n_chunks = max(workers * 4, 1)
    chunks = [indexed_rows[k::n_chunks] for k in range(n_chunks) if indexed_rows[k::n_chunks]]

    all_res = []
    if workers == 1:
        _init_worker(ctx)
        for ch in chunks:
            all_res.extend(_run_trial_batch(ch))
    else:
        with concurrent.futures.ProcessPoolExecutor(
            max_workers=workers, initializer=_init_worker, initargs=(ctx,)
        ) as ex:
            for part in ex.map(_run_trial_batch, chunks):
                all_res.extend(part)

    all_res.sort(key=lambda tup: tup[0])
    elapsed = time.perf_counter() - t0

    out_keys = (
        "T_wg_max_K", "T_wl_max_K", "T_wg_th_K", "T_wl_th_K", "T_l_out_K",
        "dp_chan_psi", "dp_total_psi", "p_out_psi", "q_th_MW_m2", "v_th_m_s", "Re_min",
    )
    Y = {k: np.array([row[idx + 1] for row in all_res], dtype=float) for idx, k in enumerate(out_keys)}
    n_p_clamped = int(sum(row[-1] for row in all_res))

    # 5. Save CSV, summary, and plots
    csv_path = out_dir / "samples.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as f:
        wtr = csv.writer(f)
        wtr.writerow(["trial"] + [m["name"] for m in meta] + list(out_keys) + ["pass_all"])
        pass_all = (
            (Y["T_wg_max_K"] <= limits["T_wg_max_K"])
            & (Y["T_wl_max_K"] <= limits["T_wl_max_K"])
            & (Y["p_out_psi"] >= limits["p_out_min_psi"])
        )
        for i in range(n_samples):
            wtr.writerow(
                [i]
                + [f"{X[i, j]:.6g}" for j in range(len(meta))]
                + [f"{Y[k][i]:.6g}" for k in out_keys]
                + [int(pass_all[i])]
            )

    info = {
        "sampler": sampler,
        "elapsed_s": elapsed,
        "workers": workers,
        "config_file": str(cfg_path.relative_to(ROOT)) if cfg_path.is_relative_to(ROOT) else str(cfg_path),
        "OF": ei_nom.OF,
        "p0_psi": ei_nom.p0_psi,
        "N_ch": N,
        "geometry_source": geom_source,
        "groups": active_groups,
        "n_p_clamped": n_p_clamped,
        "cea_grid_shape": f"{cea_grid.p_grid.size}x{cea_grid.of_grid.size}" if cea_grid else "none",
        "cea_method": cea_grid.method if cea_grid else "none",
        "n_cea_verify": args.verify_cea,
    }
    report = format_report(meta, X, Y, nom_metrics, limits, info, cea_audit)
    print("\n" + report)

    summary_path = out_dir / "summary.txt"
    summary_path.write_text(report + "\n", encoding="utf-8")

    title_suffix = f"N={n_samples:,} ({', '.join(active_groups)})"
    dist_path, torn_path = make_plots(
        out_dir, meta, X, Y, nom_metrics, limits, title_suffix, show=not args.no_show
    )
    print(f"\nSaved:\n  {summary_path}\n  {csv_path}\n  {dist_path}\n  {torn_path}")


if __name__ == "__main__":
    main()
