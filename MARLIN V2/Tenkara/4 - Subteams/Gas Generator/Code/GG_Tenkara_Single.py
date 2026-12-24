import numpy as np
import matplotlib.pyplot as plt
import sys
from pint import Quantity as Q_
from pathlib import Path
from rocketcea.cea_obj import CEA_Obj

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Inputs.Gas_Generator_DataClass import hardware as GG

cea = CEA_Obj(oxName=GG.GG_ox_type, fuelName=GG.GG_fuel_type)

# Solver settings
WEIGHT = 0.1          # under-relaxation factor
LOOP_LIMIT = 100        # maximum number of iterations
TOLERANCE = 0.1        # convergence tolerance on chamber pressure

def pc_initial(p1: Q_, p2: Q_) -> Q_:
    """Guesses initial Chamber Pressure based on inlet pressures."""
    out = 0.8 * min(p1.to('psi').m, p2.to('psi').m)
    return Q_(out, 'psi')

def get_cstar(P_c: Q_, OF: Q_) -> Q_:
    """Return c*(OF, Pc) in ft/s (from NASA CEA via RocketCEA, scaled by efficiency)."""
    cstar = cea.get_Cstar(Pc=P_c.to('psi').m, MR=OF.m)
    return GG.Cstar_eff * Q_(cstar, 'ft/s')

def calculate_mdot(cda: Q_, A: Q_, K: Q_, P_up: Q_, P_c: Q_, rho: Q_) -> Q_:
    """Incompressible orifice flow and Darcy friction model."""
    dp = max(P_up - P_c, Q_(0.0, 'psi'))
    coefficient = 0.5 / rho * (K / A**2 + 1 / cda**2)
    mdot = (dp / coefficient) ** 0.5
    return mdot.to('lb/s')

def solve_GasGen_state(P_ox: Q_, P_fu: Q_, insert_id: str) -> dict[str, Q_]:
    """Calculates Gas Generator Total State
 
    Inputs: OX and FU feed pressures (pint), insert id (str).
    Outputs: Total Mdot, Pc, OF [(str), (pint)].
 
    Method:
      Guess a chamber pressure, compute the mass flows that result from that dP,
      check whether c* of that combustion reproduces the guessed Pc, and iterate
      (under-relaxed) until the guessed and calculated Pc agree.
    """
        
    def find_mass_flows(P_c: Q_) -> tuple[Q_, Q_]:
        mdot_ox = calculate_mdot(GG.LOx_Cda, GG.LOx_line_area, GG.LOx_line_K, P_ox, P_c, GG.LOx_rho)
        fuel_cda_total = GG.IPA_Cda + GG.Film_Cda[insert_id]
        mdot_fuel = calculate_mdot(fuel_cda_total, GG.IPA_line_area, GG.IPA_line_K, P_fu, P_c, GG.IPA_rho)
        return mdot_ox, mdot_fuel
 
    def solve(Pc_guess: Q_) -> tuple[Q_, Q_, Q_]:
        mdot_ox, mdot_fuel = find_mass_flows(Pc_guess)
        total_mdot = mdot_ox + mdot_fuel
        if mdot_fuel.m != 0:
            total_OF = (mdot_ox / mdot_fuel).to('dimensionless')
        else:
            total_OF = Q_(0.0, 'dimensionless')
        cstar = get_cstar(Pc_guess, total_OF)
        Pc_calc = (cstar * total_mdot / GG.Stator_Area).to('psi')
        return total_mdot, Pc_calc, total_OF

    Pc_guess = pc_initial(P_ox, P_fu)
    for _ in range(LOOP_LIMIT):
        total_mdot, Pc_calc, total_OF = solve(Pc_guess)
        if abs(Pc_calc.to('psi').m - Pc_guess.to('psi').m) < TOLERANCE:
            if Pc_calc.to('psi').m < min(P_ox.to('psi').m, P_fu.to('psi').m):
                return {"Mdot": total_mdot.to('lb/s'), "Pc": Pc_calc.to('psi'), "OF": total_OF.to('dimensionless')}
            else:
                return {"Mdot": Q_(np.nan, 'lb/s'), "Pc": Q_(np.nan, 'psi'), "OF": Q_(np.nan, 'dimensionless')}
        Pc_guess = Pc_guess + WEIGHT * (Pc_calc - Pc_guess)
    return {"Mdot": Q_(np.nan, 'lb/s'), "Pc": Q_(np.nan, 'psi'), "OF": Q_(np.nan, 'dimensionless')}

def main():
    # Test Case
    P_ox = Q_(618, 'psi')
    P_fu = Q_(727, 'psi')
    insert_id = '15'

    out = solve_GasGen_state(P_ox, P_fu, insert_id)
    print(f"Total Mdot: {out["Mdot"].to('kg/s'):.4f~P}")
    print(f"Chamber Pressure: {out["Pc"].to('psi'):.2f~P}")
    print(f"OF Ratio: {out["OF"]:.4f~P}")

if __name__ == "__main__":
    main()