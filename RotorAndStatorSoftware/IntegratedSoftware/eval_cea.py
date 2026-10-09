"""
CEA Eval Script
Author: Amanjyoti Mridha
"""

import numpy as np
import yaml
import cea

from turbine_design import isentropic_relations as ir
from turbine_design.cea_helpers import get_chamber_properties


yaml_path = "../../v2params.yaml"
output_table_path = "output_tables/"

with open(yaml_path, 'r') as file:
    params = yaml.safe_load(file)

fuel = params['GG_fuel']
oxidizer = params['GG_oxidizer']

fuel_temp = params['GG_fuel_inlet_temp'] * params['R_to_K'] # R -> K
ox_temp = params['GG_oxidizer_inlet_temp'] * params['R_to_K'] # R -> K

mdot_range = np.linspace(0.45, 1.75, 10) * params["lbm_to_kg"] # lbs/s -> kg/s
OF_range = np.linspace(0.4, 0.8, 10) # unitless
PC_range = params['GG_chamber_design_pressure'] * np.linspace(0.3, 1.4, 10) * params["psi_to_bar"] # bar

P_nozzle_exit = params['S_design_exit_pressure'] * params["psi_to_bar"] # psi -> bar


with open(output_table_path + "cea_results.txt", "w") as f:
    for mdot in mdot_range:
        for OF in OF_range:
            for P_c in PC_range:
                print('-' * 40)
                print(f"Evaluating CEA for mdot={mdot:.2f} lbs/s, OF={OF:.2f}, P_c={P_c:.2f} psi")

                f.writelines(
                    ['-' * 40 + '\n', f"Evaluating CEA for mdot={mdot:.2f} lbs/s, OF={OF:.2f}, P_c={P_c:.2f} psi\n"]
                )
                try:
                    m_dot_fuel = mdot / (1 + OF)
                    m_dot_oxidizer = mdot - m_dot_fuel

                    print("\tFuel flow:", m_dot_fuel, "kg/s")
                    print("\tOx flow:  ", m_dot_oxidizer, "kg/s")

                    f.writelines(
                        [f"\tFuel flow: {m_dot_fuel} kg/s\n", f"\tOx flow:   {m_dot_oxidizer} kg/s\n"]
                    )

                    result = get_chamber_properties(
                        fuel,
                        oxidizer,
                        OF,
                        mdot,
                        P_c,
                        P_nozzle_exit,
                        fuel_temp,
                        ox_temp
                    )
                    print(f"Result: {result}")

                    f.writelines(
                        ["Results: \n"] + 
                        [f"\t{name}: {value}\n" for name, value in result.items()]
                    )
                except Exception as e:
                    print(f"Error evaluating CEA for mdot={mdot:.2f}, OF={OF:.2f}: {e}")
            