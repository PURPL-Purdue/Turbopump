"""
This script performs CEA calcs
Author: Amanjyoti Mridha
"""
import cea
import numpy as np

from .isentropic_relations import calc_M_from_P0_P_ratio, calc_A_ratio

def get_chamber_properties(
        fuel_name,
        oxidizer_name,
        OF,
        mdot_total,
        Pc_bar,
        P_nozzle,
        T_fuel,
        T_oxidizer
    ):
    """
    Get chamber properties for a given fuel/oxidizer combination, 
    OF ratio, target mass flow rate, and chamber pressure
    fuel_name: str
    oxidizer_name: str
    OF: float
    mdot_total: float [kg/s]
    Pc_bar: float [bar]
    P_nozzle: float [bar]
    T_fuel: float [K]
    T_oxidizer: float [K]
    """

    mdot_fuel = mdot_total / (1.0 + OF)

    mdot_oxidizer = (
        OF * mdot_total / (1.0 + OF)
    )

    reac_names = [
        fuel_name,
        oxidizer_name
    ]

    reactants = cea.Mixture(reac_names)

    products = cea.Mixture(
        reac_names,
        products_from_reactants=True
    )


    fuel_weights = np.array([
        1.0,
        0.0
    ]) # fuel stream

    oxidizer_weights = np.array([
        0.0,
        1.0
    ]) # ox stream

    weights = reactants.of_ratio_to_weights(
        oxidizer_weights,
        fuel_weights,
        OF
    ) # reactant mass fractions

    T_reactant = np.array([
        T_fuel,
        T_oxidizer
    ]) # reactant temperatures

    hc = (
        reactants.calc_property(
            cea.ENTHALPY,
            weights,
            T_reactant
        )
        / cea.R
    ) # chamber enthalpy (standard state + cp * T_reactant)

    gamma_est = 1.12 # initial guess for gamma

    solver = cea.RocketSolver(
        products,
        reactants=reactants,
        transport=True
    ) # solver for combustion chamber

    solution = cea.RocketSolution(solver)

    # Dummy nozzle geometry for obtaining
    # states at stations
    pi_p = [Pc_bar / P_nozzle] # exit

    M_exit = calc_M_from_P0_P_ratio(pi_p[0], gamma_est)
    A_ratio_exit = calc_A_ratio(M_exit, gamma_est)
    A_ratio_throat = calc_A_ratio(1.05, gamma_est)

    subar = None # [] # subonic area ratios to consider
    supar = [A_ratio_throat, A_ratio_exit] # supersonic area ratios to consider

    solver.solve(
        solution,
        weights,
        Pc_bar,
        pi_p,
        subar=subar,
        supar=supar,
        hc=hc,
        iac=True
    ) # solve for chamber + nozzle station states

    i = 0 # chamber station index

    MW = solution.MW[i]

    Ru = 8314.462618
    R_specific = Ru / MW

    results = {

        # Input flows
        "mdot_total": mdot_total,
        "mdot_fuel": mdot_fuel,
        "mdot_oxidizer": mdot_oxidizer,
        "OF": OF,

        # Chamber state
        "Pc_bar": solution.P[i],
        "Tc_K": solution.T[i],
        "rho_c": solution.density[i],
        "M_1n": solution.M[i],

        # Thermodynamics
        "MW": MW,
        "R": R_specific,
        "CP_eq": solution.cp_eq[i],
        "CP_fr": solution.cp_fr[i],
        "gamma_s": solution.gamma_s[i],
        "c_star": solution.c_star[i],

        # Additional quantities
        "enthalpy": solution.enthalpy[i],
        "internal_energy": solution.energy[i],
        "gibbs_energy": solution.gibbs_energy[i],
        "viscosity": solution.viscosity[i],
        "conductivity_eq": solution.conductivity_eq[i],
        "conductivity_fr": solution.conductivity_fr[i],

        # additional stations
        "throat_CP_eq": solution.cp_eq[1],
        "throat_CP_fr": solution.cp_fr[1],
        "throat_gamma_s": solution.gamma_s[1],
        "exit_CP_eq": solution.cp_eq[2],
        "exit_CP_fr": solution.cp_fr[2],
        "exit_gamma_s": solution.gamma_s[2],

        # Units lookup
        "units": {
            "mdot_total": "kg/s",
            "mdot_fuel": "kg/s",
            "mdot_oxidizer": "kg/s",
            "OF": "unitless",
            "Pc_bar": "bar",
            "Tc_K": "K",
            "rho_c": "kg/m^3",
            "M_1n": "unitless",
            "MW": "g/mol",
            "R": "J/kg-K",
            "CP_eq": "kJ/kg-K",
            "CP_fr": "kJ/kg-K",
            "gamma_s": "unitless",
            "c_star": "m/s",
            "enthalpy": "J/kg",
            "internal_energy": "J/kg",
            "gibbs_energy": "J/kg",
            "viscosity": "mP",
            "conductivity_eq": "W/cm-K",
            "conductivity_fr": "W/cm-K",
            "throat_CP_eq": "kJ/kg-K",
            "throat_CP_fr": "kJ/kg-K",
            "throat_gamma_s": "unitless",
            "exit_CP_eq": "kJ/kg-K",
            "exit_CP_fr": "kJ/kg-K",
            "exit_gamma_s": "unitless",
        }
    }

    return results
