#!/usr/bin/env python3
"""
Generate a Fluent-ready 50-point piecewise-linear supercritical IPA property
table (270-1100 K at 5.50 MPa by default) using the exact same equations as
coolant/data/make_ipa_gemini.py (zero duplicated physics).

Why 50 points and 270-1100 K:
    - Ansys Fluent caps piecewise-linear material tables at 50 points per property.
    - Dense spacing around T_pc = 517 K (1 K from 512-522 K) preserves the
      pseudocritical cp peak and steep density drop.
    - Extended from 850 K to 1100 K (smooth supercritical gas branch) so Fluent
      never clamps wall-side fluid properties during CHT iterations or hot spots.

All entries are COMPUTED from the models in make_ipa_gemini.py (VT-PR-MC +
DIPPR-107, DIPPR-101/Lucas-to-Chung 1988 hybrid mu, Polar-Calibrated
Stiel-Thodos 1964 k).
Per-property extrapolation flags match ipa_gemini.csv; above 600 K no
experimental 2-propanol EOS data exist (and real IPA begins thermal
decomposition/coking around 700-800 K on copper).

Usage:
    python coolant/data/make_ipa_fluent.py          # regenerate ipa_fluent_5p5MPa.csv
    python coolant/data/make_ipa_fluent.py --check  # verify CSV matches generator
"""
import argparse
import hashlib
import io
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import make_ipa_gemini as src

DEFAULT_P_MPA = 5.50
DEFAULT_OUT = pathlib.Path(__file__).resolve().parent / "ipa_fluent_5p5MPa.csv"

# 50 points total (Fluent piecewise-linear limit):
#   - 10-20 K in cold liquid (dense enough for exponential mu(T))
#   - 1 K across the 5.50 MPa pseudocritical peak (512-522 K, T_pc = 517 K)
#   - 5-10 K through post-peak recovery (530-600 K)
#   - 50-100 K on the smooth gas-like tail (650-1100 K)
T_GRID_FLUENT = [
    270, 280, 293, 305, 320, 335, 350, 370, 390, 410,
    430, 450, 470, 485, 495, 502, 507, 510, 512, 513,
    514, 515, 516, 517, 518, 519, 520, 521, 522, 524,
    526, 528, 530, 535, 540, 545, 550, 560, 570, 585,
    600, 650, 700, 750, 800, 850, 900, 950, 1000, 1100,
]
assert len(T_GRID_FLUENT) == 50


def render_csv(p_MPa: float = DEFAULT_P_MPA) -> str:
    if p_MPa < 5.0 or p_MPa > 6.0:
        raise ValueError(f"p_MPa={p_MPa} outside supercritical range [5.0, 6.0] MPa")
    P_Pa = p_MPa * 1e6
    buf = io.StringIO()
    buf.write(
        "T_K,rho_kg_m3,cp_J_kgK,k_W_mK,mu_Pa_s,"
        "rho_extrap,cp_extrap,mu_extrap,k_extrap\n"
    )
    for T in T_GRID_FLUENT:
        Tf = float(T)
        rho, cp, _ = src.vt_pr_mc(Tf, P_Pa)
        mu_val = src.mu_ipa_hybrid(Tf, P_Pa, rho)
        k_val = src.k_stiel_thodos_polar(Tf, rho)
        rho_ex = "no" if (280 <= T <= 508) else "yes"
        cp_ex  = "no" if (280 <= T <= 508) else "yes"
        mu_ex  = "no" if (290 <= T <= 403) else "yes"
        k_ex   = "no" if (290 <= T <= 350) else "yes"
        buf.write(
            f"{T},{rho:.2f},{cp:.1f},{k_val:.5f},{mu_val:.5e},"
            f"{rho_ex},{cp_ex},{mu_ex},{k_ex}\n"
        )
    return buf.getvalue()


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate or verify Fluent 50-pt IPA table")
    parser.add_argument("--pressure-mpa", type=float, default=DEFAULT_P_MPA)
    parser.add_argument("--out", type=pathlib.Path, default=DEFAULT_OUT)
    parser.add_argument("--check", action="store_true", help="Verify existing CSV matches generator")
    args = parser.parse_args()

    text = render_csv(args.pressure_mpa)
    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()

    if args.check:
        existing = args.out.read_text(encoding="utf-8")
        if existing != text:
            print(f"MISMATCH: {args.out} differs from generator output", file=sys.stderr)
            return 1
        print(f"OK: {args.out} matches generator ({len(T_GRID_FLUENT)} rows @ {args.pressure_mpa:.2f} MPa, sha256={digest})")
        return 0

    args.out.write_text(text, encoding="utf-8", newline="\n")
    print(f"Wrote {args.out} ({len(T_GRID_FLUENT)} rows @ {args.pressure_mpa:.2f} MPa, sha256={digest})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
