#!/usr/bin/env python3
"""
Regenerate coolant/data/ipa_gemini.csv — supercritical 2-propanol (IPA, CAS 67-63-0)
thermophysical property table from:
    reports/Isopropyl Alcohol Regenerative Cooling Dataset 2.pdf (Section 7.1)

Grid:
    P = [5.00, 5.25, 5.50, 5.75, 6.00] MPa  (all supercritical; Pc = 4.762 MPa)
    T = 270..460 K (10 K), 470..495 K (5 K), 500..530 K (1 K), 535..540 K (5 K),
        550..850 K (10 K)  [90 T x 5 P = 450 rows]
    (Refined from Section 7.1's 5 K grid to 1 K over 500-530 K to resolve the
    pseudocritical cp peak across 5.00-6.00 MPa; every original 330-row grid point
    is preserved verbatim.)

Models (all table entries are computed from these equations, not direct measurements):
    - rho, cp, h : VT-PR-MC EOS (Chemeo RefData 24-809-7) + DIPPR Eq. 107 Cp0
                   (Perry's Chemical Engineers' Handbook, 9th ed., Table 2-155, Compound 297)
    - mu         : Hybrid liquid-to-supercritical viscosity:
                   * T <= 390 K: DIPPR Eq. 101 liquid mu + DIPPR Eq. 101 Psat
                     (Perry's 8th ed., 2-propanol) with Lucas (1981) high-P correction
                     (Reid, Prausnitz & Poling, 4th ed.) — matches Pang (2007) /
                     Kerscher (2024) primary data within -2.3% to +1.4% (293-353 K)
                   * 390-430 K: C1 cosine blend in ln(mu) across natural ~415 K crossover
                   * T >= 430 K: Full Chung, Ajlan, Lee & Starling (1988) dense-fluid mu
                     (Ind. Eng. Chem. Res. 27(4):671-679; kappa = 0.143); continuous across T_pc
    - k          : Polar-Calibrated Stiel & Thodos (1964) excess k (AIChE J. 10:26;
                   Zc_eff = 0.286) + Chemeo low-P gas k0(T)

Usage:
    python coolant/data/make_ipa_gemini.py          # regenerate ipa_gemini.csv
    python coolant/data/make_ipa_gemini.py --check  # verify ipa_gemini.csv matches script
"""
import argparse
import hashlib
import io
import pathlib
import sys

import numpy as np

# --- Single consistent constant set (EOS + Transport) ---
R     = 8.314462618   # J/(mol*K)
M_KG  = 0.060095      # kg/mol
M_G   = 60.095        # g/mol
TC    = 508.15        # K
PC    = 4762000.0     # Pa (4.762 MPa)
VC    = 223.0         # cm^3/mol
RHOC  = M_KG / (VC * 1e-6)           # 269.4843 kg/m^3
ZC    = PC * (VC * 1e-6) / (R * TC)  # 0.2513438
OMEGA = 0.6673
MU_D  = 1.66          # Debye
KAPPA = 0.143         # Chung et al. (1984, 1988) published i-propanol association factor

# --- DIPPR Eq. 107 Ideal-Gas Cp0 & analytical H0 (Perry's 9th ed., Table 2-155, Compound 297) ---
C1, C2, C3, C4, C5 = 0.73145e5, 2.03130e5, 1937.50, 1.48150e5, 843.37


def cp0_mol(T: float) -> float:
    x, y = C3 / T, C5 / T
    return (C1 + C2 * (x / np.sinh(x))**2 + C4 * (y / np.cosh(y))**2) / 1000.0


def h0_mol(T: float, Tref: float = 273.15) -> float:
    def H_indef(t: float) -> float:
        return (C1 * t + C2 * C3 / np.tanh(C3 / t) - C4 * C5 * np.tanh(C5 / t)) / 1000.0
    return H_indef(T) - H_indef(Tref)


# --- VT-PR-MC EOS (Chemeo RefData 24-809-7) ---
MC_C1, MC_C2, MC_C3 = 1.12377, 1.52475, -2.78861
C_VT = 3.16114e-6     # m^3/mol (v_VT = v_PR - C_VT)
AC_PR = 0.4572355289213822 * R**2 * TC**2 / PC
B_PR  = 0.0777960739038885 * R * TC / PC


def vt_pr_mc(T: float, P: float):
    Tr = T / TC
    sq = np.sqrt(Tr)
    x = 1.0 - sq
    dxdT = -0.5 / (TC * sq)
    d2xdT2 = 0.25 / (TC**2 * Tr**1.5)
    if T <= TC:
        u = 1.0 + MC_C1 * x + MC_C2 * x**2 + MC_C3 * x**3
        du_dx = MC_C1 + 2.0 * MC_C2 * x + 3.0 * MC_C3 * x**2
        d2u_dx2 = 2.0 * MC_C2 + 6.0 * MC_C3 * x
    else:
        u = 1.0 + MC_C1 * x
        du_dx = MC_C1
        d2u_dx2 = 0.0
    a = AC_PR * u**2
    du_dT = du_dx * dxdT
    d2u_dT2 = d2u_dx2 * dxdT**2 + du_dx * d2xdT2
    dadT = AC_PR * 2.0 * u * du_dT
    d2adT2 = AC_PR * 2.0 * (du_dT**2 + u * d2u_dT2)

    A = a * P / (R * T)**2
    B = B_PR * P / (R * T)
    coeffs = [1.0, -(1.0 - B), (A - 3.0 * B**2 - 2.0 * B), -(A * B - B**2 - B**3)]
    roots = sorted([r.real for r in np.roots(coeffs) if abs(r.imag) < 1e-9 and r.real > B])

    def lnphi(Z: float) -> float:
        s2 = np.sqrt(2.0)
        return (Z - 1.0) - np.log(Z - B) - (A / (2.0 * s2 * B)) * np.log(
            (Z + (1.0 + s2) * B) / (Z + (1.0 - s2) * B)
        )

    Z = roots[0] if (len(roots) == 1 or lnphi(roots[0]) <= lnphi(roots[-1])) else roots[-1]
    v_pr = Z * R * T / P
    v_vt = v_pr - C_VT
    rho = M_KG / v_vt

    s2 = np.sqrt(2.0)
    L = np.log((v_pr + (1.0 + s2) * B_PR) / (v_pr + (1.0 - s2) * B_PR))
    h_res = R * T * (Z - 1.0) + ((T * dadT - a) / (2.0 * s2 * B_PR)) * L - P * C_VT
    cv_res = (T * d2adT2 / (2.0 * s2 * B_PR)) * L
    d1 = v_pr - B_PR
    d2 = v_pr**2 + 2.0 * B_PR * v_pr - B_PR**2
    dPdT = R / d1 - dadT / d2
    dPdv = -R * T / d1**2 + a * (2.0 * v_pr + 2.0 * B_PR) / d2**2
    cp_res = cv_res - T * (dPdT**2) / dPdv - R
    cp = (cp0_mol(T) + cp_res) / M_KG
    return rho, cp, h_res


# Anchor enthalpy to EES/IIR convention: h(sat liq, 273.15 K) = 200,000 J/kg
H_OFFSET = 200000.0 - (h0_mol(273.15) + vt_pr_mc(273.15, 1150.0)[2]) / M_KG

# --- Full Chung et al. (1988) Dense-Fluid Viscosity [Pa*s] ---
E_COEFF = [
    ( 6.32402,    50.4119,   -51.6801,   1189.02  ),  # E1
    ( 1.2102e-3,  -1.1536e-3, -6.2571e-3,   0.037283), # E2
    ( 5.28346,   254.209,   -168.481,    3898.27  ),  # E3
    ( 6.62263,    38.0957,    -8.46414,    31.4178),  # E4
    (19.7454,      7.63034,  -14.3544,     31.5267),  # E5
    (-1.89992,   -12.5367,     4.98529,   -18.1507),  # E6
    (24.2745,      3.44945,  -11.2913,     69.3466),  # E7
    ( 0.79716,     1.11764,    0.012348,   -4.11661), # E8
    (-0.23816,     0.067695,  -0.81630,     4.02528), # E9
    ( 0.068629,    0.34793,    0.59256,    -0.72663), # E10
]


def mu_chung_dense(T: float, rho: float, kap: float = KAPPA) -> float:
    mu_r = 131.3 * MU_D / np.sqrt(VC * TC)
    Fc = 1.0 - 0.2756 * OMEGA + 0.059035 * (mu_r**4) + kap
    Tstar = 1.2593 * (T / TC)
    Ov = (1.16145 * (Tstar**(-0.14874))
          + 0.52487 * np.exp(-0.77320 * Tstar)
          + 2.16178 * np.exp(-2.43787 * Tstar))
    eta0 = 40.785e-7 * Fc * np.sqrt(M_G * T) / ((VC**(2.0 / 3.0)) * Ov)

    y = (rho / M_KG) * 1e-6 * VC / 6.0
    G1 = (1.0 - 0.5 * y) / ((1.0 - y)**3)
    E = [a + b * OMEGA + c * (mu_r**4) + d * kap for (a, b, c, d) in E_COEFF]
    G2 = (E[0] * ((1.0 - np.exp(-E[3] * y)) / y)
          + E[1] * G1 * np.exp(E[4] * y)
          + E[2] * G1) / (E[0] * E[3] + E[1] + E[2])
    eta_ss = E[6] * (y**2) * G2 * np.exp(E[7] + E[8] / Tstar + E[9] / (Tstar**2))
    eta_k = eta0 * (1.0 / G2 + E[5] * y)
    eta_p = 36.344e-7 * np.sqrt(M_G * TC) / (VC**(2.0 / 3.0)) * eta_ss
    return eta_k + eta_p


# --- Compressed-Liquid Viscosity: DIPPR Eq. 101 (Perry's 8th ed.) + Lucas (1981) [Pa*s] ---
# Removes Chung (1988)'s -16% cold-liquid bias at 293 K (where rho/rhoc ~ 2.95)
# and blends smoothly in ln(mu) into Chung across their natural ~415 K crossover.
MU_DIPPR_A, MU_DIPPR_B, MU_DIPPR_C = -8.8918, 2357.6, -0.91376
VP_DIPPR_A, VP_DIPPR_B, VP_DIPPR_C, VP_DIPPR_D, VP_DIPPR_E = (
    96.094, -8575.4, -10.292, 1.6665e-17, 6.0
)
MU_BLEND_T_LO, MU_BLEND_T_HI = 390.0, 430.0


def psat_dippr101(T: float) -> float:
    """2-Propanol vapor pressure [Pa], DIPPR Eq. 101 (Perry's 8th ed., 185.26-508.3 K)."""
    if T >= TC:
        return PC
    return float(np.exp(
        VP_DIPPR_A + VP_DIPPR_B / T + VP_DIPPR_C * np.log(T) + VP_DIPPR_D * (T**VP_DIPPR_E)
    ))


def mu_dippr_lucas(T: float, P: float) -> float:
    """Compressed-liquid viscosity [Pa*s]: DIPPR Eq. 101 sat-liq + Lucas (1981) P correction."""
    mu_sat = float(np.exp(MU_DIPPR_A + MU_DIPPR_B / T + MU_DIPPR_C * np.log(T)))
    Psat = psat_dippr101(T)
    Tr = min(T / TC, 1.0)
    C = Tr * (Tr * (Tr * (Tr * (Tr * (Tr * (15.6719 * Tr - 59.8127)
        + 96.1209) - 84.8291) + 44.1706) - 13.404) + 2.1616) - 0.07921
    D = 0.3257 * ((1.0039 - Tr**2.573)**(-0.2906)) - 0.2086
    A = 0.9991 - 4.674e-4 / (1.0523 * (Tr**(-0.03877)) - 1.0513)
    dPr = max((P - Psat) / PC, 0.0)
    return float(mu_sat * (1.0 + D * ((dPr / 2.118)**A)) / (1.0 + C * OMEGA * dPr))


def mu_ipa_hybrid(T: float, P: float, rho: float) -> float:
    """
    Hybrid dense-fluid viscosity [Pa*s]:
      T <= 390 K : DIPPR Eq. 101 + Lucas (1981)
      390-430 K  : C1 cosine blend in ln(mu) across natural ~415 K crossover
      T >= 430 K : Full Chung et al. (1988) dense-fluid viscosity
    """
    if T <= MU_BLEND_T_LO:
        return mu_dippr_lucas(T, P)
    if T >= MU_BLEND_T_HI:
        return mu_chung_dense(T, rho)
    s = (T - MU_BLEND_T_LO) / (MU_BLEND_T_HI - MU_BLEND_T_LO)
    w = 0.5 * (1.0 - float(np.cos(np.pi * s)))
    m_lo = mu_dippr_lucas(T, P)
    m_hi = mu_chung_dense(T, rho)
    return float(np.exp((1.0 - w) * np.log(m_lo) + w * np.log(m_hi)))


# --- Polar-Calibrated Stiel & Thodos (1964) Dense-Fluid Thermal Conductivity [W/(m*K)] ---
GAMMA_ST = 210.0 * ((TC * (M_G**3) / ((PC / 1e5)**4))**(1.0 / 6.0))
ZC_EFF_ST = 0.286


def k_stiel_thodos_polar(T: float, rho: float) -> float:
    rhor = rho / RHOC
    if rhor < 0.5:
        f_r = 1.22e-2 * (np.exp(0.535 * rhor) - 1.0)
    elif rhor < 2.0:
        f_r = 1.14e-2 * (np.exp(0.670 * rhor) - 1.069)
    else:
        f_r = 2.60e-3 * (np.exp(1.155 * rhor) + 2.016)
    k0 = 4.61209e-7 * (T**1.82344)
    return k0 + f_r / (GAMMA_ST * (ZC_EFF_ST**5))


DEFAULT_OUT = pathlib.Path(__file__).resolve().parent / "ipa_gemini.csv"

T_GRID = (
    list(range(270, 470, 10))
    + list(range(470, 500, 5))
    + list(range(500, 531, 1))
    + [535, 540]
    + list(range(550, 860, 10))
)
P_GRID = [5.00, 5.25, 5.50, 5.75, 6.00]


def render_csv() -> str:
    buf = io.StringIO()
    buf.write(
        "T_K,P_MPa,rho_kg_m3,mu_Pa_s,k_W_mK,cp_J_kgK,h_J_kg,Pr,"
        "rho_extrap,cp_extrap,mu_extrap,k_extrap\n"
    )
    for P_MPa in P_GRID:
        P_Pa = P_MPa * 1e6
        for T in T_GRID:
            Tf = float(T)
            rho, cp, hres = vt_pr_mc(Tf, P_Pa)
            h_val = (h0_mol(Tf) + hres) / M_KG + H_OFFSET
            mu_val = mu_ipa_hybrid(Tf, P_Pa, rho)
            k_val = k_stiel_thodos_polar(Tf, rho)
            Pr_val = mu_val * cp / k_val
            rho_ex = "no" if (280 <= T <= 508) else "yes"
            cp_ex  = "no" if (280 <= T <= 508) else "yes"
            mu_ex  = "no" if (290 <= T <= 403) else "yes"
            k_ex   = "no" if (290 <= T <= 350) else "yes"
            buf.write(
                f"{T},{P_MPa:.2f},{rho:.2f},{mu_val:.5e},{k_val:.5f},"
                f"{cp:.1f},{h_val:.0f},{Pr_val:.3f},{rho_ex},{cp_ex},{mu_ex},{k_ex}\n"
            )
    return buf.getvalue()


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate or verify ipa_gemini.csv")
    parser.add_argument("--out", type=pathlib.Path, default=DEFAULT_OUT)
    parser.add_argument("--check", action="store_true", help="Verify existing CSV matches generator")
    args = parser.parse_args()

    text = render_csv()
    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()

    if args.check:
        existing = args.out.read_text(encoding="utf-8")
        if existing != text:
            print(f"MISMATCH: {args.out} differs from generator output", file=sys.stderr)
            return 1
        print(f"OK: {args.out} matches generator ({len(T_GRID) * len(P_GRID)} rows, sha256={digest})")
        return 0

    args.out.write_text(text, encoding="utf-8", newline="\n")
    print(f"Wrote {args.out} ({len(T_GRID) * len(P_GRID)} rows, sha256={digest})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
