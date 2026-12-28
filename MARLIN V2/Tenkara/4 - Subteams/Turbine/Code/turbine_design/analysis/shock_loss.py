"""
Oblique Shock Loss Estimate (into stagnation pressure loss) before I did Moekel 
Author: Amanjyoti Mridha
"""

import numpy as np
from scipy.optimize import brentq

def Y_oblique(beta_lower, beta_upper, beta_flow, P02_rel, P2, M2_rel, gamma, no_warn=False):
    """Rotor leading-edge oblique-shock loss coefficient; angles in degrees."""
    if P02_rel <= 0 or P2 <= 0 or M2_rel <= 1 or gamma <= 1:
        raise ValueError("Invalid pressure, Mach number, or gamma.")

    # Positive CCW angles; positive turn denotes compression.
    theta_l = np.deg2rad(beta_flow - beta_lower)
    theta_u = np.deg2rad(beta_upper - beta_flow)

    # Select the compressive side with the larger positive turn.
    turns = [theta_l, theta_u]
    theta = max(turns)

    if theta <= 1e-12:
        return 0.0

    # Mach angle and theta-beta-Mach relation.
    mu = np.arcsin(1.0 / M2_rel)

    def f(sigma):
        Mn2_sq = M2_rel**2 * np.sin(sigma)**2
        return (
            2.0 / np.tan(sigma)
            * (Mn2_sq - 1.0)
            / (M2_rel**2 * (gamma + np.cos(2.0 * sigma)) + 2.0)
            - np.tan(theta)
        )

    # Find the weak-shock root.
    sigmas = np.linspace(mu + 1e-8, np.pi / 2 - 1e-8, 1000)
    roots = [(a, b) for a, b, fa, fb in zip(
        sigmas[:-1], sigmas[1:], [f(s) for s in sigmas[:-1]],
        [f(s) for s in sigmas[1:]]
    ) if fa * fb < 0]

    if not roots:
        # raise ValueError("No attached oblique-shock solution exists.")

        if not no_warn:
            print(f"Warning: No attached oblique-shock solution exists for "
                f"beta_lower={beta_lower:.4f}, beta_upper={beta_upper:.4f}, "
                f"beta_flow={beta_flow:.4f}, P02_rel={P02_rel:.4f}, "
                f"P2={P2:.4f}, M2_rel={M2_rel:.4f}, gamma={gamma:.4f}. "
                f"theta={np.rad2deg(theta):.4f} deg, mu={np.rad2deg(mu):.4f} deg. "
                f"Using normal-shock fallback.")
        return Y_normal_shock(P02_rel, P2, M2_rel, gamma)

    sigma = brentq(f, *roots[0])
    assert type(sigma) is float, "Root-finding failed to converge."
    Mn2_sq = M2_rel**2 * np.sin(sigma)**2

    # Static pressure immediately behind the shock.
    P3 = P2 * (1 + 2 * gamma / (gamma + 1) * (Mn2_sq - 1))

    # Relative stagnation pressure ratio across the shock.
    P03_P02 = (
        ((gamma + 1) * Mn2_sq / ((gamma - 1) * Mn2_sq + 2))
        ** (gamma / (gamma - 1))
        * ((gamma + 1) / (2 * gamma * Mn2_sq - (gamma - 1)))
        ** (1 / (gamma - 1))
    )
    P03_rel = P02_rel * P03_P02

    if P03_rel <= P3:
        raise ValueError("P03_rel must exceed P3 for this loss definition.")

    return (P02_rel - P03_rel) / (P03_rel - P3)


def Y_normal_shock(P02_rel, P2, M2_rel, gamma):
    """Normal-shock fallback for detached/blunt leading-edge flow."""
    if P02_rel <= 0 or P2 <= 0 or M2_rel <= 1 or gamma <= 1:
        raise ValueError("Invalid pressure, Mach number, or gamma.")

    M2n_sq = M2_rel**2
    P3 = P2 * (1 + 2 * gamma / (gamma + 1) * (M2n_sq - 1))
    P03_P02 = (
        ((gamma + 1) * M2n_sq / ((gamma - 1) * M2n_sq + 2))
        ** (gamma / (gamma - 1))
        * ((gamma + 1) / (2 * gamma * M2n_sq - (gamma - 1)))
        ** (1 / (gamma - 1))
    )
    P03_rel = P02_rel * P03_P02

    if P03_rel <= P3:
        raise ValueError("Nonpositive loss-coefficient denominator.")

    return (P02_rel - P03_rel) / (P03_rel - P3)
