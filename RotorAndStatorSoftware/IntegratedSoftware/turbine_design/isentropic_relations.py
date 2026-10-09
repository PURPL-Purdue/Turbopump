"""
Functions for common isentropic relations for compressible flow
Author: Amanjyoti Mridha
"""

import numpy as np
from scipy.optimize import fsolve, least_squares, minimize

def calc_A_ratio(M, gamma):
    """
    Calculates A/A* for given M and gamma for istentropic flow
    """
    return ((gamma + 1) / 2) ** (-(gamma + 1) / (2 * (gamma - 1))) * (1 + (gamma - 1) / 2 * M**2)**((gamma + 1) / (2 * (gamma - 1))) / M

def calc_M_from_A_star_ratio(A_ratio, gamma, subsonic=True):
    """
    Calculates M for given A/A* and gamma for istentropic flow
    If solution not found, returns 1
    """
    
    def equation(M):
        return calc_A_ratio(M, gamma) - A_ratio
    
    if subsonic:
        M_initial_guess = 0.5
        bounds = (0, 1)
    else:
        M_initial_guess = 2.0
        bounds = (1, np.inf)
    
    # M_solution, = fsolve(equation, M_initial_guess)
    result = least_squares(equation, M_initial_guess, bounds=bounds)
    if not result.success:
        print("Warning: Could not find a solution for M from A/A* ratio. Check inputs.")
        return 1
    return result.x[0]

def calc_M_from_A_ratio(A_ratio, gamma, M1):
    """
    Calculates M2 for given A1/A2, will return 1 if flow is choked
    """
    if M1 == 1:
        if A_ratio == 1:
            return 1;
        elif A_ratio > 1: # converging (A1>A2) -> subsonic (not very realistic case)
            return calc_M_from_A_star_ratio(A_ratio, gamma, subsonic=True)
        else: # A1 < A2 -> diverging -> supersonic
            # going from choked up to supersonic
            return calc_M_from_A_star_ratio(A_ratio, gamma, subsonic=False)
    
    A1_A_star = calc_A_ratio(M1, gamma)
    if M1 < 1 and A1_A_star <= A_ratio: # A* > A2 => A1/A* < A1/A2
        return 1.0  # Choked flow
    elif M1 > 1 and A1_A_star <= A_ratio: # A* > A2 => A1/A* < A1/A2
        return 1.0  # Choked flow but unrealistic to approach from supersonic
    else:
        A2_A_star = A1_A_star / A_ratio
        return calc_M_from_A_star_ratio(A2_A_star, gamma, subsonic=(M1 < 1))

def calc_M_from_P0_P_ratio(P_ratio, gamma):
    """
    Calculates M for given P0/P, will return 1 if flow is choked
    """
    assert P_ratio > 0, "P_ratio must be positive"
    M = np.sqrt((2 / (gamma - 1)) * (P_ratio ** ((gamma - 1) / gamma) - 1))
    return M

def calc_P0_P_ratio(M, gamma):
    """
    Calculates P0/P for given M and gamma for istentropic flow
    """
    return (1 + (gamma - 1) / 2 * M**2) ** (gamma / (gamma - 1))

def calc_T0_T_ratio(M, gamma):
    """
    Calculates T0/T for given M and gamma for istentropic flow
    """
    return 1 + (gamma - 1) / 2 * M**2

def calc_rho0_rho_ratio(M, gamma):
    """
    Calculates rho0/rho for given M and gamma for istentropic flow
    """
    return (1 + (gamma - 1) / 2 * M**2) ** (1 / (gamma - 1))

def calc_P_P0_ratio(M, gamma):
    """
    Calculates P/P0 for given M and gamma for istentropic flow
    """
    return 1 / calc_P0_P_ratio(M, gamma)

def calc_T_T0_ratio(M, gamma):
    """
    Calculates T/T0 for given M and gamma for istentropic flow
    """
    return 1 / calc_T0_T_ratio(M, gamma)

def calc_rho_rho0_ratio(M, gamma):
    """
    Calculates rho/rho0 for given M and gamma for istentropic flow
    """
    return 1 / calc_rho0_rho_ratio(M, gamma)

def calc_G_func(M, gamma):
    """
    Calculates theoretical G function for M and gamma
    """
    return (1 + gamma * M**2) / (1 + (gamma - 1) / 2 * M**2)**(gamma / (gamma - 1))

def calculate_D_func(M, gamma):
    """
    Calculates theoretical D function for M and gamma
    """
    return M / (1 + (gamma - 1) / 2 * M**2)**((gamma + 1) / (2 * (gamma - 1)))

def calculate_N_func(M, gamma):
    """
    Calculates theoretical N function for M and gamma
    """
    return calculate_D_func(M, gamma) / calc_G_func(M, gamma)

def calculate_cp(gamma, R):
    """
    Calculates specific heat at constant pressure (cp) for given gamma and gas constant R
    """
    return gamma * R / (gamma - 1)

def calc_pres_temp(gamma, P0=None, T0=None, P=None, T=None):
    """
    Calculates (T2/T1) = (P2/P1)^((gamma-1)/gamma) for 
    arbitrary combination of P2, P1, T2, T1. Returns a dictionary with all four values.
    Specify any 3 of the four parameters (P2, P1, T2, T1) and the function will calculate the missing one.
    """
    if P0 is not None and P is not None:
        T0_T = (P0 / P) ** ((gamma - 1) / gamma)
        T0 = T0_T * T if T is not None else T0
        T = T0 / T0_T if T0 is not None else T
    elif T0 is not None and T is not None:
        P0_P = (T0 / T) ** (gamma / (gamma - 1))
        P0 = P0_P * P if P is not None else P0
        P = P0 / P0_P if P0 is not None else P
    else:
        raise ValueError("Insufficient information provided. Provide either (P0, P) or (T0, T).")
    
    return {"P0": P0, "T0": T0, "P": P, "T": T}

def calc_mdot(gamma, M, A, P0, T0, R):
    """
    Calculates mass flow rate (mdot) for given gamma, M, area A, stagnation pressure P0, stagnation temperature T0, and gas constant R
    """
    return A * P0 * np.sqrt(gamma / (R * T0)) * M * (1 + (gamma - 1) / 2 * M**2) ** (-(gamma + 1) / (2 * (gamma - 1)))

def calc_A_from_mdot(gamma, M, mdot, P0, T0, R):
    """
    Calculates area (A) from mass flow rate (mdot) for given gamma, M, stagnation pressure P0, stagnation temperature T0, and gas constant R
    """
    return mdot / (P0 * np.sqrt(gamma / (R * T0)) * M * (1 + (gamma - 1) / 2 * M**2) ** (-(gamma + 1) / (2 * (gamma - 1))))