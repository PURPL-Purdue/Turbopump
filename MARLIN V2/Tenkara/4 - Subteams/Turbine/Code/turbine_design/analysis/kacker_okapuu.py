from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Literal, Optional
import numpy as np
from CoolProp.CoolProp import PropsSI
from scipy.integrate import cumulative_trapezoid as cumtrapz

from ..classes import Stage, Stator, Rotor, Stator_Thermodynamic_State, Rotor_Thermodynamic_State
import gas.gas_dynamics as gd
import gas.isentropic_relations as ir

import math
from typing import Callable, Optional


"""
Kacker-Okapuu loss
"""
@dataclass
class KOLoss:
    Y: float # overall
    chi_Re: float # reynolds correction factor
    Y_P: float # profile loss
    Y_shock: float # shock loss
    Y_S: float # secondary loss
    Y_TC: float # tip clearance loss
    Y_Te: float # trailing edge loss
    K_P: float # Mach factor
    M_in_H: float # hub Mach number
    # delta_eta_tip: Optional[float] = 0.0   # only for unshrouded blades (not included in Y)
    delta_eta_tip_eta_0: Optional[float] = 0.0  # only for unshrouded blades (not included in Y) delta_eta/delta_eta_0


def nasa_kacker_okapuu_loss(
    *,
    ko_data,
    Re: float,
    M_in: float, M_out: float,
    P_in: float, P_out: float, # static pressures (shock term)
    gamma: float,
    rH_rT: float, # hub-to-tip radius ratio
    row: Literal["stator", "rotor"],
    alpha_in_deg: float, alpha_out_deg: float, # flow angles (signed, same frame for desc)
    beta_in_deg: float, beta_out_deg: float, # metal angles (kind of confusing convention but as KO wrote)
    chord: float, axial_chord: float, height: float, pitch: float,
    te_thickness: float, # trailing-edge thickness (for dE_te)
    A_t: float, # throat area (exit)
    t_max: float, # max thickness (for t_max/c)
    k: float, # tip clearance
    chi_i: float = 1.0, # incidence factor
    chi_AR: float = 1.0, # aspect-ratio factor
    alpha_in_prime_deg: Optional[float] = None, # defaults to alpha_in
    shrouded: bool = False,
    k_eff: Optional[float] = None, # effective tip clearance k' (shrouded)
    tip_clearance: Optional[float] = None, # tau (unshrouded)
    # eta_0: Optional[float] = None, # zero-clearance efficiency (if shrouded)
    rT_rm: float = 1.0, # r_T / r_m (unshrouded)
    use_CFM: bool = True, # use CFM correction for supersonic exit (said to be troublesome tho)
    gamma_2: Optional[float] = None, # if want to vary from in to out 
    debug: bool = False
) -> KOLoss:
    """
    i based on NASA implementation Kacker-Okapuu loss model but made some corrections

    Angles: signed flow angles from axial, same frame for in and out (so a
    stator is 0 -> +70, a rotor is e.g. +20 -> -60; use relative angles for
    rotors). Then tan(alpha_in)-tan(alpha_out) is the turning term, and the
    mean angle is tan(alpha_m) = 0.5*(tan(in)+tan(out)).

    pitch = s
    M_in = M1 for stator, M2_rel for rotor
    M_out = M2 for stator, M3_rel for rotor
    alpha_in_deg = alpha1 for stator, beta1 for rotor
    alpha_out_deg = alpha2 for stator, beta2 for rotor
    beta_in_deg = blade inlet metal angle
    beta_out_deg = blade exit metal angle
    """

    if debug:
        # print all inputs
        print(f"Re: {Re}, M_in: {M_in}, M_out: {M_out}, P_in: {P_in}, P_out: {P_out}, gamma: {gamma}")
        print(f"rH_rT: {rH_rT}, row: {row}, alpha_in_deg: {alpha_in_deg}, alpha_out_deg: {alpha_out_deg}, beta_in_deg: {beta_in_deg}, beta_out_deg: {beta_out_deg}")
        print(f"chord: {chord}, axial_chord: {axial_chord}, height: {height}, pitch: {pitch}, te_thickness: {te_thickness}, A_t: {A_t}, t_max: {t_max}, k: {k}")
        print(f"chi_i: {chi_i}, chi_AR: {chi_AR}, alpha_in_prime_deg: {alpha_in_prime_deg}, shrouded: {shrouded}, k_eff: {k_eff}, tip_clearance: {tip_clearance}, rT_rm: {rT_rm}, use_CFM: {use_CFM}, gamma_2: {gamma_2}")

    c = chord
    b = axial_chord
    pitch_to_chord = pitch / chord
    h = height
    gamma_2 = gamma if gamma_2 is None else gamma_2
    if row == "stator":
        beta1_rad = np.abs(np.radians(beta_in_deg)) # Metal angle from fig 3
        alpha1_rad = np.abs(np.radians(alpha_in_deg)) # Flow angle
        alpha2_rad = np.abs(np.radians(alpha_out_deg)) # Flow angle at exit which is metal angle
        beta2_rad = alpha2_rad                  
        alpham_rad = (alpha1_rad + alpha2_rad)*0.5
        M1 = M_in
        M2 = M_out
        
        beta1_deg = np.abs(np.degrees(beta1_rad))
        alpha2_deg = np.abs(np.degrees(alpha2_rad))
        Yp_beta0 = ko_data['Fig01_beta0'](float(pitch_to_chord), alpha2_deg)  # when beta1 = 0 
        Yp_beta1_alpha2 = ko_data['Fig02'](float(pitch_to_chord), alpha2_deg) # When beta1 = alpha2
        t_max_c = ko_data['Fig04'](beta1_deg+alpha2_deg)
    else:
        alpha1_rad = np.abs(np.radians(alpha_in_deg)) # Flow angle (relative tho, again weird convention but KO generlized for both Stator and Rotor)
        beta1_rad = np.abs(np.radians(beta_in_deg)) # metal angles are stored as degrees 
        beta2_rad = np.abs((np.radians(beta_out_deg)))
        alpha2_rad = np.abs((np.radians(beta_out_deg))) # Flow angle at exit which is metal angle
        alpham_rad = (beta1_rad + beta2_rad)*0.5
        M1 = M_in 
        M2 = M_out

        beta1_deg = np.abs(np.degrees(beta1_rad))
        alpha2_deg = np.abs(np.degrees(beta2_rad))
        Yp_beta0 = ko_data['Fig01_beta0'](float(pitch_to_chord), alpha2_deg)  # when beta1 = 0 
        Yp_beta1_alpha2 = ko_data['Fig02'](float(pitch_to_chord), alpha2_deg) # When beta1 = alpha2
        t_max_c = ko_data['Fig04'](beta1_deg+alpha2_deg)
    
    ratio = beta1_rad / alpha2_rad
    Yp_amdc = (Yp_beta0 + np.abs(ratio) * ratio * (Yp_beta1_alpha2-Yp_beta0)) * ((t_max_c)/0.2)**(ratio) # Eqn 2, AMDC = Ainley Mathieson Dunham Came
    
    # Shock Loss
    if M1>=0.4: # You'll have imaginary numbers if M1<0.4
        dP_q1_hub = 0.75*(M1-0.4)**1.75 # Eqn 4, this is at the hub
        dP_q1_shock = rH_rT * dP_q1_hub # Eqn 5
        # Eqn 6: convert the inlet-q shock loss to the exit dynamic-head basis using the
        # isentropic dynamic-head fraction q/P0 = 1 - (1 + (gamma-1)/2 M^2)^(-gamma/(gamma-1)).
        # The (-gamma/(gamma-1)) exponent was dropped in the original port and is restored
        # here (cf. the trailing-edge denominator below, which uses it correctly). The
        # spurious static-pressure ratio P1/P2 is removed: the q/P0 terms already carry the
        # per-row total-pressure normalization, so the conversion is the q1/q2 ratio.
        q1_frac = 1-(1+(gamma-1)/2*M1**2)**(-gamma/(gamma-1))
        q2_frac = 1-(1+(gamma_2-1)/2*M2**2)**(-gamma_2/(gamma_2-1))
        Y_shock = dP_q1_shock * q1_frac/q2_frac # Eqn 6
        Y_shock = Y_shock
    else:
        Y_shock = 0
    
    if M2 <= 0.2:
        K1 = 1
    else:
        K1 = 1-1.25*(M2-0.2)
    K2 = (M1/M2)**2 
    Kp = 1-K2*(1-K1)
    
    if (M2>1) and (use_CFM is True):
        CFM = 1+60*(M2-1)**2    # Eqn 9 
    else:
        CFM = 1
    
    Yp = 0.914 * (2/3*Yp_amdc*Kp + Y_shock) # Eqn 8 Subsonic regime 
    if M2>1:
        Yp = Yp*CFM
    
    f_ar = (1-0.25*np.sqrt(2-h/c)) / (h/c) if h/c<=2 else 1/(h/c)
    alpham = np.arctan(0.5*(np.tan(alpha1_rad) - np.tan(alpha2_rad)))
    Cl_sc = 2*(np.tan(alpha1_rad)+np.tan(alpha2_rad))*np.cos(alpham)
    Ys_amdc = 0.0334 *f_ar *np.cos(alpha2_rad)/np.cos(beta1_rad) * (Cl_sc)**2 * np.cos(alpha2_rad)**2 / np.cos(alpham)**3
    # Secondary Loss
    if h>0: # h is calculated from tip clearance. When h is 0 there is no tip clearance  
        K3 = 1/(h/(b))**2       # Fig 13, it's actually bx in the picture which is the axial chord; h is 0 this causes nan
        Ks = 1-K3*(1-Kp)        # Eqn 15
        Ks = max(Ks, 0.0)
        Ys = 1.2*Ys_amdc*Ks     # Eqn 16
        Ys = max(Ys, 0) 
    else:
        K3 = 0
        Ks = 0 
        Ys = 0 
    
    # Trailing Edge
    if np.abs(beta1_deg-np.degrees(beta2_rad))<5: # impulse turbine the inlet and exit angles are the same
        delta_phi2 = ko_data['Fig14_Impulse'](float(te_thickness / A_t))
    else:
        delta_phi2 = ko_data['Fig14_Axial_Entry'](float(te_thickness / A_t))
    
    Ytet = (1-(gamma-1)/2 * M2**2 * (1/(1-delta_phi2)-1)) **(-gamma/(gamma-1)) - 1 # Equation 18
    Ytet = Ytet / (1-(1+(gamma-1)/2*M2**2)**(-gamma/(gamma-1)))
    
    # Tip Clearance
    delta_eta_tip_eta_0 = None
    if k > 0 and shrouded:
        kprime = tip_clearance/(3)**0.42 # Number of seals 
        Ytc = 0.37*c/h * (kprime/c)**0.78 * Cl_sc**2 * np.cos(alpha2_rad)**2 / np.cos(alpham)**3
    elif k > 0:
        Ytc = 0
        delta_eta_tip_eta_0 = 0.93 * rT_rm * k / (h * np.cos(alpha2_rad))
    else:
        Ytc = 0
        
    if Re <= 2E5:
        f_re = (Re/2E5)**-0.4 
    elif Re<1E6:
        f_re = 1 
    else:
        f_re = (Re/1E6)**-0.2
    
    Yt = Yp*f_re + Ys + Ytet + Ytc 
    loss = KOLoss(Y=Yt, chi_Re=f_re, Y_P=Yp, Y_shock=Y_shock, Y_S=Ys,
                  Y_Tl=Ytc, Y_Te=Ytet, K_P=Kp, M_in_H=M1, delta_eta_tip_eta_0=delta_eta_tip_eta_0)
    return loss


"""
OLD ATTEMPT, DON'T USE
"""
# def kacker_okapuu_loss(
#     *,
#     ko_data,
#     Re: float,
#     M_in: float, M_out: float,
#     P_in: float, P_out: float, # static pressures (shock term)
#     gamma: float,
#     rH_rT: float, # hub-to-tip radius ratio
#     row: Literal["stator", "rotor"],
#     alpha_in_deg: float, alpha_out_deg: float, # signed, same frame (see below)
#     chord: float, axial_chord: float, height: float,
#     Y_P_i0: float, # zero-incidence profile loss (A-M chart / correlation)
#     chi_i: float = 1.0, # incidence factor
#     chi_AR: float = 1.0, # aspect-ratio factor
#     dE_te: float = 0.0, # trailing-edge energy-loss coeff (Delta E_Te)
#     alpha_in_prime_deg: Optional[float] = None, # defaults to alpha_in
#     shrouded: bool = False,
#     k_eff: Optional[float] = None, # effective tip clearance k' (shrouded)
#     tip_clearance: Optional[float] = None, # tau (unshrouded)
#     eta_0: Optional[float] = None, # zero-clearance efficiency (unshrouded)
#     rT_rm: float = 1.0, # r_T / r_m (unshrouded)
# ) -> KOLoss:
#     """
#     DONT USE: i was experimenting with this but better to use the other one
#     Kacker-Okapuu loss: Y = chi_Re*Y_P + Y_S + Y_Tl + Y_Te.
#     """
#     g = gamma
#     a = (g - 1.0) / 2.0
#     e = g / (g - 1.0)
#     t_in, t_out = (math.tan(math.radians(x)) for x in (alpha_in_deg, alpha_out_deg))
#     c_out = math.cos(math.radians(alpha_out_deg))
#     c_in_p = math.cos(math.radians(alpha_in_prime_deg if alpha_in_prime_deg is not None
#                                    else alpha_in_deg))
#     c_m = math.cos(math.atan(0.5 * (t_in + t_out)))
#     turn2 = 4.0 * (t_in - t_out) ** 2

#     # Reynolds correction (eq. 11)
#     if Re <= 2e5:
#         chi_Re = (Re / 2e5) ** -0.4
#     elif Re < 1e6:
#         chi_Re = 1.0
#     else:
#         chi_Re = (Re / 1e6) ** -0.2

#     # Mach factor
#     K_P = 1.0 if M_out <= 0.2 else 1.0 - 1.25 * (M_out - 0.2) * (M_in / M_out) ** 2

#     # shock loss (eq. 13)
#     K = 1.8 if row == "stator" else 5.2
#     M_in_H = M_in * (1.0 + K * abs(rH_rT - 1.0) ** 2.2)
#     dM = M_in_H - 0.4
#     if dM <= 0.0 or M_out <= 0.0:
#         Y_shock = 0.0
#     else:
#         num = 1.0 - (1.0 + a * M_in**2) ** e
#         den = 1.0 - (1.0 + a * M_out**2) ** e
#         Y_shock = 0.75 * dM**1.75 * rH_rT * (P_in / P_out) * num / den

#     # profile loss (eq. 12)
#     Y_P = 0.914 * ((2.0 / 3.0) * K_P * chi_i * Y_P_i0 + Y_shock)

#     # secondary loss (eq. 14)
#     Y_S = (0.04 * (chord / height) * chi_AR * turn2
#            * (c_out**2 / c_m) * (c_out / c_in_p)
#            * (1.0 - (axial_chord / height) ** 2 * (1.0 - K_P)))

#     # trailing-edge loss (eq. 15)
#     if M_out < 1e-6:
#         Y_Te = dE_te / (1.0 - dE_te)
#     else:
#         d = 1.0 / (1.0 - dE_te) - 1.0
#         num = (1.0 - a * M_out**2 * d) ** (-e) - 1.0
#         den = 1.0 - (1.0 + a * M_out**2) ** (-e)
#         Y_Te = num / den

#     # tip leakage
#     Y_Tl, d_eta = 0.0, 0.0
#     if shrouded:
#         if k_eff is None:
#             raise ValueError("shrouded=True needs k_eff")
#         Y_Tl = (0.37 * (chord / height) * (k_eff / chord) ** 0.78 * turn2
#                 * c_out**2 / c_m**3)
#     elif tip_clearance is not None and eta_0 is not None:
#         d_eta = 0.93 * rT_rm * tip_clearance / (height * c_out) * eta_0

#     Y = chi_Re * Y_P + Y_S + Y_Tl + Y_Te
#     return KOLoss(Y=Y, chi_Re=chi_Re, Y_P=Y_P, Y_shock=Y_shock, Y_S=Y_S,
#                   Y_Tl=Y_Tl, Y_Te=Y_Te, K_P=K_P, M_in_H=M_in_H,
#                   delta_eta_tip=d_eta)