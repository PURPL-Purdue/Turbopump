"""
Turbine Design & GG Param Sweep
Author: Amanjyoti Mridha
"""

import numpy as np
import yaml
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import pandas as pd
import os
import pickle
import json
import cea
import tkinter as tk
from tkinter import ttk

import multiprocessing as mp
from itertools import product
from functools import partial
import traceback


import turbine_design.structure_functions as sf
import turbine_design.stator_functions as stf
import turbine_design.analysis_functions as af
import turbine_design.turbine_blade_gen as tbg
import turbine_design.turbine_functions as tf
import turbine_design.isentropic_relations as ir
from turbine_design.cea_helpers import get_chamber_properties

import turbine_design.tabbed_figures as tabbed_figures
import turbine_design.helpers as helpers


def eval_stator_turbine_geom(cea_results, params, output_folder):
    """
    cea results:

    cea_results = {
    
            # Input flows
            "mdot_total": mdot_total, kg/s
            "mdot_fuel": mdot_fuel, kg/s
            "mdot_oxidizer": mdot_oxidizer, kg/s
            "OF": OF,
    
            # Chamber state
            "Pc_bar": solution.P[i], bar
            "Tc_K": solution.T[i], K
            "rho_c": solution.density[i], kg/m^3
            "M_1n": solution.M[i], g/mol (M 1/n state)
            
            # Thermodynamics
            "MW": MW, g/mol
            "R": R_specific, J/(kg*K)
            "CP_eq": solution.cp_eq[i], kJ/(kg*K)
            "CP_fr": solution.cp_fr[i], kJ/(kg*K)
            "gamma_s": solution.gamma_s[i],
            "c_star": solution.c_star[i],
    
            # Additional quantities
            "enthalpy": solution.enthalpy[i], kJ/kg
            "internal_energy": solution.energy[i], kJ/kg
            "gibbs_energy": solution.gibbs_energy[i], kJ/kg
        }
    """

    if not os.path.exists(output_folder):
        os.makedirs(output_folder)
        print(f"Output folder '{output_folder}' created.")

    if not output_folder.endswith("/"):
        output_folder += "/"

    ## HOT GAS CONSTANTS

    P_0 = cea_results["Pc_bar"] * params['bar_to_pa'] # [Pa]
    P_e = params['S_design_exit_pressure'] * params['psi_to_pa'] # [Pa]
    P_A = P_e # [Pa]
    m_dot = cea_results["mdot_total"] # [kg/s]
    T_0 = cea_results["Tc_K"] # [K]
    gamma = cea_results["gamma_s"] # [unitless]
    R = cea_results["R"] # [J/(kg*K)]
    m_m = cea_results["MW"] # [kg/mol]
    num_nozzle = params['S_number_nozzles'] # [unitless]

    ## GAS CONSTANTS TABLE

    gas_constants_table = pd.DataFrame({
        "Parameter": [
            "Inlet Total Pressure (Pa)",
            "Exit Total Pressure (Pa)",
            "Ambient Pressure (Pa)",
            "Mass Flow Rate (kg/s)",
            "Inlet Total Temperature (K)",
            "Specific Heat Ratio (unitless)",
            "Gas Constant (J/(kg*K))",
            "Molar Mass (kg/mol)",
            "Number of Nozzles (unitless)"
        ],
        "Value": [
            P_0,
            P_e,
            P_A,
            m_dot,
            T_0,
            gamma,
            R,
            m_m,
            num_nozzle
        ]
    })
    gas_constants_table.to_csv(f"{output_folder}gas_constants.csv", index=False)

    ## NOZZLE CALCULATIONS

    R_S = R # stf.calc_R_S(R, m_m) # [J/(kg*K)]
    rho_0 = stf.calc_rho_0(P_0, R_S, T_0) # [kg/m^3]
    v_e = stf.calc_v_e(T_0, R_S, gamma, P_e, P_0) # [m/s]

    T_throat = stf.calc_T_throat(T_0, gamma) # [K]
    P_throat = stf.calc_P_throat(P_0, gamma) # [Pa]
    rho_throat = stf.calc_rho_throat(P_throat, R_S, T_throat) # [kg/m^3]
    v_throat = stf.calc_v_throat(gamma, R_S, T_throat) # [m/s]
    A_throat = stf.calc_A_throat(m_dot, rho_throat, v_throat) # [m^2]

    M_e = stf.calc_M_e(P_e, P_0, gamma) # [unitless]
    rho_e = stf.calc_rho_e(rho_0, M_e, gamma)
    A_e = stf.calc_A_e(m_dot, rho_e, v_e) # [m^2]
    T_e = stf.calc_T_e(T_0, gamma, M_e) # [K]

    r_throat = stf.calc_r_throat(A_throat) # [m]
    r_e = stf.calc_r_e(A_e) # [m]

    A_throat_n = stf.calc_A_throat_n(A_throat, num_nozzle) # [m^2]
    A_e_n = stf.calc_A_e_n(A_e, num_nozzle) # [m^2]
    r_throat_n = stf.calc_r_throat_n(A_throat_n) # [m]
    r_e_n = stf.calc_r_e_n(A_e_n) # [m]
    dist_n = stf.calc_dist_n(r_throat_n, r_e_n) # [m]

    P_nozzle_out_total = P_e * (1 + (gamma - 1) / 2 * M_e**2) ** (gamma / (gamma - 1))

    ## NOZZLE TABLE

    nozzle_table = pd.DataFrame({
        "Parameter": [
            "Inlet Total Pressure (Pa)",
            "Exit Total Pressure (Pa)",
            "Ambient Pressure (Pa)",
            "Mass Flow Rate (kg/s)",
            "Inlet Total Temperature (K)",
            "Specific Heat Ratio (unitless)",
            "Gas Constant (J/(kg*K))",
            "Molar Mass (kg/mol)",
            "Number of Nozzles (unitless)",
            "Specific Gas Constant (J/(kg*K))",
            "Inlet Density (kg/m^3)",
            "Exit Velocity (m/s)",
            "Throat Temperature (K)",
            "Throat Pressure (Pa)",
            "Throat Density (kg/m^3)",
            "Throat Velocity (m/s)",
            "Throat Area (m^2)",
            "Exit Mach Number (unitless)",
            "Exit Density (kg/m^3)",
            "Exit Area (m^2)",
            "Exit Temperature (K)",
            "Throat Radius (m)",
            "Exit Radius (m)",
            "Nozzle Throat Area (m^2)",
            "Nozzle Exit Area (m^2)",
            "Nozzle Throat Radius (m)",
            "Nozzle Exit Radius (m)",
            "Nozzle Length (m)",
            "Nozzle Exit Total Pressure (Pa)"
        ],
        "Value": [
            P_0,
            P_e,
            P_A,
            m_dot,
            T_0,
            gamma,
            R,
            m_m,
            num_nozzle,
            R_S, 
            rho_0, 
            v_e, 
            T_throat, 
            P_throat, 
            rho_throat, 
            v_throat, 
            A_throat, 
            M_e, 
            rho_e, 
            A_e, 
            T_e, 
            r_throat, 
            r_e, 
            A_throat_n, 
            A_e_n, 
            r_throat_n, 
            r_e_n, 
            dist_n, 
            P_nozzle_out_total]
    })

    nozzle_table.to_csv(f"{output_folder}nozzle_parameters.csv", index=False)

    ## TURBINE CALCULATIONS

    rotor_radius = params['T_rotor_radius'] * params['in_to_m'] # [m]
    blade_height = params['T_blade_height'] * params['mm_to_m'] # [m]
    hub_radius = rotor_radius - blade_height # [m]

    expected_horsepower_values = {}
    for predicted_efficiency in np.linspace(0.2, 0.7, 10):
        try:
            sub_dir = f"{output_folder}pred_eff_{predicted_efficiency:.2f}/"

            if not os.path.exists(sub_dir):
                os.makedirs(sub_dir)
                print(f"Subfolder '{sub_dir}' created.")
            else:
                print(f"Subfolder '{sub_dir}' already exists. Skipping calculation")
                continue

            turbine_horsepower = params['T_design_power_output'] / predicted_efficiency # [HP]
            blade_solidity = eval(params['T_blade_solidity']) # [unitless]
            turbine_rpm = params['T_design_rpm'] # [RPM]

            mean_radius = (rotor_radius + hub_radius) / 2 # [m]
            turbine_torque = turbine_horsepower * 5252 / turbine_rpm * params['lbft_to_nm'] # [N*m]
            degree_of_reacion = 0 # [unitless]
            num_blades = params['T_num_blades'] # [unitless]
            num_blades_effective = int(num_blades * params['T_partial_admission']) # [unitless]
            chord = params['T_chord'] * params['cm_to_m'] # [m]
            blade_spacing = 2 * np.pi * mean_radius / num_blades # [m]
            beta_guess = 60 # [degrees] initial guess for relative angle, refined later
            min_blade_thickness = 0.002 # [m] minimum blade thickness at the root
            inlet_area = 0.0025 # [m^2] initial guess for inlet area
            pitch = 2 * np.pi * mean_radius / num_blades # [m]

            # velocity triangle calculations
            v1, v2, w, u, alpha1, alpha2, beta = tf.rotor_back_calculate(
                turbine_rpm, 
                turbine_torque/num_blades_effective, 
                m_dot/num_blades_effective,
                np.deg2rad(beta_guess),
                mean_radius,
                v_e
            )

            alpha2 = np.mod(alpha2, 2 * np.pi) # ensure alpha2 is between 0 and 2pi

            print(f"v1: {v1:.1f} m/s, v2: {v2:.1f} m/s, w: {w:.1f} m/s, u: {u:.1f} m/s, alpha1: {np.rad2deg(alpha1):.1f} deg, alpha2: {np.rad2deg(alpha2):.1f} deg, beta: {np.rad2deg(beta):.1f} deg")

            print(type(blade_solidity))
            vel_tri = tf.plot_velocity_triangles(v1, v2, u, w, w, chord, 0, beta, -beta, alpha1, -alpha2, NO_VIS=True, RETURN_IMAGE=True)
            vel_tri_path = f"{sub_dir}velocity_triangles.png"
            vel_tri.save(vel_tri_path)

            # Zweifel loading coefficient
            zweifel_coeff = af.calc_zweifel_loading_coefficient(blade_solidity, np.deg2rad(beta), np.deg2rad(beta), w, w)
            print(f"Zweifel loading coefficient: {zweifel_coeff:.3f} (target between 0.8 and 1.0)")

            # blade geometry generation
            kacker_okapuu_data = af.load_kacker_okapuu_data(path_str="/KackerOkapuu/kackerokapuu.pkl")
            target_distance = 0.0028
            rounds = 0.01785
            x_lower, y_lower, x_upper, y_upper, distances, dist_plot_params = tbg.compute_geometry(
                chord, 
                np.degrees(beta), 
                target_distance, 
                blade_spacing, 
                rounds, 
                output_excel=True, 
                output_path=f"{sub_dir}design_table.xlsx"
            )
            geom_image = tbg.plot_blade_geometry(x_lower, y_lower, x_upper, y_upper, NO_VIS=True, RETURN_IMAGE=True)
            geom_image_path = f"{sub_dir}blade_geometry.png"
            geom_image.save(geom_image_path)

            # plot the distances along the blade
            print("Plotting distances along the blade...")
            dist_image, _, _ = tbg.compute_distances_and_plot(*dist_plot_params, NO_VIS=True, RETURN_IMAGE=True)
            dist_image_path = f"{sub_dir}blade_distances.png"
            dist_image.save(dist_image_path)

            # efficiency calculations
            M_inlet_rel = w / np.sqrt(gamma * R_S * T_e)
            M_inlet_abs = v1 / np.sqrt(gamma * R_S * T_e)
            M_outlet_abs = v2 / np.sqrt(gamma * R_S * T_e)
            # C_p =  (10.8660+11.6259+12.9042)/3 * 0.238845896632776 # from textbook: 0.652 # Btu/(lb * deg F)
            C_p = cea_results["CP_eq"] * params['J_KG_K_to_BTU_LBM_R'] # Btu/(lb * deg F)
            T_stator_inlet_imperial = T_0 * 9/5 # [R]

            GAMMA = 1.1201
            P_OUT_STATIC = 2.0684e+05 # [Pa]
            TOTAL_PRESSURE_RATIO = 2.4132e+06 / P_0 # [unitless]
            Q_FREESTREAM = 0.5 * rho_e * w**2
            REYNOLDS_NUM = rho_e * w * chord / params['T_dynamic_viscosity'] # [unitless]
            RH_RT = hub_radius / rotor_radius # [unitless]
            PRESSURE_RATIO = 1 # [unitless] 
            R_INLET = 733.98 # [J/(kg*K)] specific gas constant
            P_INLET = 2.0684e+05 # [Pa] 

            n_total, expected_hp = af.calculate_blade_design_efficiency(
                distances, 
                target_distance, 
                chord,
                blade_height,
                pitch,
                alpha1,
                alpha2,
                beta,
                C_p,
                turbine_horsepower,
                cea_results["mdot_total"] / params['lbm_to_kg'], # lbs/s
                GAMMA,
                TOTAL_PRESSURE_RATIO,
                Q_FREESTREAM,
                REYNOLDS_NUM,
                RH_RT,
                PRESSURE_RATIO,
                R,
                T_e,
                T_stator_inlet_imperial,
                P_INLET,
                M_inlet_rel,
                M_inlet_rel, # outlet rel is the same
                kacker_okapuu_data)

            print(f"Predicted turbine efficiency: {n_total:.3f} (expected horsepower: {expected_hp:.1f} HP)")
            expected_torque  = expected_hp * 5252 / turbine_rpm * params['lbft_to_nm']
            expected_horsepower_values[predicted_efficiency] = expected_hp
            print(f"Expected torque: {expected_torque:.1f} Nm (design torque: {turbine_torque:.1f} Nm)")


            # write turbine results to csv
            turbine_table = pd.DataFrame({
                "Parameter": [
                    "Mean Radius (m)",
                    "Blade Height (m)",
                    "Hub Radius (m)",
                    "Rotor Radius (m)",
                    "Blade Solidity (unitless)",
                    "Turbine RPM (RPM)",
                    "Turbine Torque (Nm)",
                    "Expected Torque (Nm)",
                    "Degree of Reaction (unitless)",
                    "Number of Blades (unitless)",
                    "Chord (m)",
                    "Blade Spacing (m)",
                    "Inlet Area (m^2)",
                    "Inlet Velocity (m/s)",
                    "Outlet Velocity (m/s)",
                    "Relative Velocity (m/s)",
                    "Inlet Absolute Angle (deg)",
                    "Outlet Absolute Angle (deg)",
                    "Inlet Relative Angle (deg)",
                    "Zweifel Loading Coefficient (unitless)",
                    "Predicted Turbine Efficiency (unitless)",
                    "Expected Horsepower (HP)"
                ],
                "Value": [
                    mean_radius,
                    blade_height,
                    hub_radius,
                    rotor_radius,
                    blade_solidity,
                    turbine_rpm,
                    turbine_torque,
                    expected_torque,
                    degree_of_reacion,
                    num_blades,
                    chord,
                    blade_spacing,
                    inlet_area,
                    v1,
                    v2,
                    w,
                    np.rad2deg(alpha1),
                    np.rad2deg(alpha2),
                    np.rad2deg(beta),
                    zweifel_coeff,
                    n_total,
                    expected_hp
                ]
            })

            turbine_table.to_csv(f"{sub_dir}turbine_parameters.csv", index=False)
        except Exception as e:
            print(f"Error evaluating turbine geometry for predicted efficiency {predicted_efficiency:.2f}: {e}")
            expected_horsepower_values[predicted_efficiency] = 0

    return expected_horsepower_values


# yaml_path = "../../v2params.yaml"
# output_table_path = "output_tables/"

# with open(yaml_path, 'r') as file:
#     params = yaml.safe_load(file)

# output_folder = "gg_param_sweep_results"

# output_path = output_table_path + output_folder

# if os.path.exists(output_path):
#     print(f"Output folder '{output_path}' already exists. Overwriting...")
# else:
#     os.makedirs(output_path)
#     print(f"Output folder '{output_path}' created.")

# output_path = output_path + "/"


# fuel = params['GG_fuel']
# oxidizer = params['GG_oxidizer']

# fuel_temp = params['GG_fuel_inlet_temp'] * params['R_to_K'] # R -> K
# ox_temp = params['GG_oxidizer_inlet_temp'] * params['R_to_K'] # R -> K

# mdot_range = np.linspace(0.85, 1.75, 10) * params["lbm_to_kg"] # lbs/s -> kg/s
# OF_range = np.linspace(0.4, 0.8, 10) # unitless
# PC_range = params['GG_chamber_design_pressure'] * np.linspace(0.6, 1.4, 10) * params["psi_to_bar"] # bar

# P_nozzle_exit = 30 # psi

# with open(output_path + "cea_results.txt", "w") as f:
#     for mdot in mdot_range:
#         for OF in OF_range:
#             for P_c in PC_range:
#                 print('-' * 40)
#                 print(f"Evaluating CEA for mdot={mdot:.2f} lbs/s, OF={OF:.2f}, P_c={P_c:.2f} psi")

#                 f.writelines(
#                     ['-' * 40 + '\n', f"Evaluating CEA for mdot={mdot:.2f} lbs/s, OF={OF:.2f}, P_c={P_c:.2f} psi\n"]
#                 )
#                 try:
#                     m_dot_fuel = mdot / (1 + OF)
#                     m_dot_oxidizer = mdot - m_dot_fuel

#                     print("\tFuel flow:", m_dot_fuel, "kg/s")
#                     print("\tOx flow:  ", m_dot_oxidizer, "kg/s")

#                     f.writelines(
#                         [f"\tFuel flow: {m_dot_fuel} kg/s\n", f"\tOx flow:   {m_dot_oxidizer} kg/s\n"]
#                     )

#                     result = get_chamber_properties(
#                         fuel,
#                         oxidizer,
#                         OF,
#                         mdot,
#                         P_c,
#                         P_nozzle_exit,
#                         fuel_temp,
#                         ox_temp
#                     )
#                     print(f"Result: {result}")

#                     f.writelines(
#                         ["Results: \n"] + 
#                         [f"\t{name}: {value}\n" for name, value in result.items()]
#                     )

#                     subfolder_path = f"{output_path}mdot_{mdot:.2f}_OF_{OF:.2f}_Pc_{P_c:.2f}/"
#                     if not os.path.exists(subfolder_path):
#                         os.makedirs(subfolder_path)
#                         print(f"Subfolder '{subfolder_path}' created.")

#                     expected_hp_values = eval_stator_turbine_geom(result, params, subfolder_path)

#                     working_hp_values = {key:expected_hp_values[key] for key in expected_hp_values if expected_hp_values[key] >= params['T_design_power_output']}

#                     f.writelines(
#                         ["Expected Horsepower Values: \n"] + 
#                         [f"\tPredicted Efficiency: {key:.2f}, Expected HP: {value:.1f}\n" for key, value in expected_hp_values.items()]
#                     )
#                 except Exception as e:
#                     print(f"Error evaluating CEA for mdot={mdot:.2f}, OF={OF:.2f}: {e}")


def evaluate_case(case, fuel, oxidizer, fuel_temp, ox_temp,
                  P_nozzle_exit, params, output_path):
    mdot, OF, P_c = case

    try:
        m_dot_fuel = mdot / (1.0 + OF)
        m_dot_oxidizer = mdot - m_dot_fuel

        result = get_chamber_properties(
            fuel, oxidizer,
            OF, mdot,
            P_c,
            P_nozzle_exit,
            fuel_temp,
            ox_temp
        )

        subfolder_name = (f"mdot_{mdot:.6f}_OF_{OF:.6f}_Pc_{P_c:.6f}")
        subfolder_path = os.path.join(output_path, subfolder_name)
        os.makedirs(subfolder_path, exist_ok=True)

        expected_hp_values = eval_stator_turbine_geom(result, params, subfolder_path)
        working_hp_values = {
            key: value
            for key, value in expected_hp_values.items()
            if value >= params['T_design_power_output']
        }

        return {
            "success": True,

            "mdot": mdot,
            "OF": OF,
            "P_c": P_c,

            "m_dot_fuel": m_dot_fuel,
            "m_dot_oxidizer": m_dot_oxidizer,

            "result": result,

            "expected_hp_values": expected_hp_values,
            "working_hp_values": working_hp_values,

            "error": None
        }

    except Exception as e:

        return {
            "success": False,

            "mdot": mdot,
            "OF": OF,
            "P_c": P_c,

            "error": str(e),

            "traceback": traceback.format_exc()
        }



def main():

    yaml_path = "../../v2params.yaml"
    output_table_path = "output_tables/"

    with open(yaml_path, 'r') as file:
        params = yaml.safe_load(file)

    output_folder = "gg_param_sweep_results"

    output_path = os.path.join(output_table_path, output_folder)

    if os.path.exists(output_path):
        print(f"Output folder '{output_path}' already exists.")
        print("Results may be overwritten.")
    else:
        os.makedirs(output_path)
        print(f"Output folder '{output_path}' created.")

    fuel = params['GG_fuel']
    oxidizer = params['GG_oxidizer']

    fuel_temp = params['GG_fuel_inlet_temp'] * params['R_to_K']
    ox_temp = params['GG_oxidizer_inlet_temp'] * params['R_to_K']

    # 0.4 - 1.5
    mdot_range = np.linspace(0.1, 1.0, 20) * params["lbm_to_kg"]
    OF_range = np.linspace(0.15, 0.75, 35)
    PC_range = params['GG_chamber_design_pressure'] * np.linspace(0.45, 1.4, 10) * params["psi_to_bar"]

    P_nozzle_exit = params['S_design_exit_pressure'] * params["psi_to_bar"]  # psi -> bar

    cases = list(product(
        mdot_range,
        OF_range,
        PC_range
    ))

    # shuffle cases
    np.random.shuffle(cases)

    print(f"\nTotal cases: {len(cases)}")

    worker = partial(
        evaluate_case,
        fuel=fuel,
        oxidizer=oxidizer,
        fuel_temp=fuel_temp,
        ox_temp=ox_temp,
        P_nozzle_exit=P_nozzle_exit,
        params=params,
        output_path=output_path
    )

    num_processes = max(1, mp.cpu_count() - 1)
    print(f"Using {num_processes} worker processes")

    results = []
    num_cases = len(cases)

    root = tk.Tk()
    root.title("Processing Cases")
    root.geometry("450x150")
    root.resizable(False, False)
    process_label = tk.Label(
        root,
        text=f"Processes: {num_processes}"
    )
    process_label.pack(pady=(15, 5))
    progress_label = tk.Label(
        root,
        text=f"Completed: 0 / {num_cases}"
    )
    progress_label.pack(pady=5)
    progress_bar = ttk.Progressbar(
        root,
        orient="horizontal",
        length=380,
        mode="determinate",
        maximum=num_cases
    )
    progress_bar.pack(pady=5)
    status_label = tk.Label(
        root,
        text="Starting...",
        anchor="center"
    )
    status_label.pack(pady=5)
    root.update()

    with mp.Pool(
        processes=num_processes
    ) as pool:

        for i, case_result in enumerate(
            pool.imap_unordered(
                worker,
                cases,
                chunksize=1
            ),
            start=1
        ):

            results.append(case_result)

            mdot = case_result["mdot"]
            OF = case_result["OF"]
            P_c = case_result["P_c"]

            if case_result["success"]:

                print(
                    f"[{i}/{len(cases)}] "
                    f"Finished "
                    f"mdot={mdot:.6f}, "
                    f"OF={OF:.3f}, "
                    f"Pc={P_c:.3f}"
                )

                status = (
                    f"Finished | "
                    f"mdot={mdot:.6f}, "
                    f"OF={OF:.3f}, "
                    f"Pc={P_c:.3f}"
                )

            else:
                print(
                    f"[{i}/{len(cases)}] "
                    f"FAILED "
                    f"mdot={mdot:.6f}, "
                    f"OF={OF:.3f}, "
                    f"Pc={P_c:.3f}"
                )
                print(
                    case_result["error"]
                )

                status = (
                    f"FAILED | "
                    f"mdot={mdot:.6f}, "
                    f"OF={OF:.3f}, "
                    f"Pc={P_c:.3f}"
                )

            
            progress_bar["value"] = i
            progress_label.config(
                text=f"Completed: {i} / {num_cases}"
            )
            status_label.config(
                text=status
            )
            root.update_idletasks()
            root.update()


    progress_bar["value"] = num_cases
    progress_label.config(
        text=f"Completed: {num_cases} / {num_cases}"
    )
    status_label.config(
        text="All cases completed!"
    )
    root.update_idletasks()
    root.update()
    root.after(500, root.destroy)
    root.mainloop()

    results_file = os.path.join(
        output_path,
        "cea_results.txt"
    )

    with open(results_file, "w") as f:
        for case_result in results:

            f.write("-" * 40 + "\n")

            mdot = case_result["mdot"]
            OF = case_result["OF"]
            P_c = case_result["P_c"]

            f.write(f"mdot = {mdot:.8f} kg/s\n")
            f.write(f"OF   = {OF:.8f}\n")
            f.write(f"Pc   = {P_c:.8f}\n")

            if not case_result["success"]:
                f.write("\nSTATUS: FAILED\n")
                f.write(f"Error: {case_result['error']}\n")
                f.write("\nTraceback:\n")
                f.write(case_result["traceback"])
                f.write("\n\n")
                continue

            f.write("\nMass Flows:\n")
            f.write(f"\tFuel: {case_result['m_dot_fuel']:.8e} kg/s\n")
            f.write(f"\tOxidizer: {case_result['m_dot_oxidizer']:.8e} kg/s\n")

            f.write("\nCEA Results:\n")
            for name, value in case_result["result"].items():
                f.write(f"\t{name}: {value}\n")


            f.write("\nExpected Horsepower Values:\n")
            for efficiency, hp in case_result["expected_hp_values"].items():

                f.write(
                    f"\tPredicted Efficiency: "
                    f"{efficiency:.4f}, "
                    f"Expected HP: "
                    f"{hp:.4f}\n"
                )
            f.write("\nWorking Horsepower Values:\n")
            for efficiency, hp in case_result["working_hp_values"].items():
                f.write(
                    f"\tPredicted Efficiency: "
                    f"{efficiency:.4f}, "
                    f"Expected HP: "
                    f"{hp:.4f}\n"
                )

            f.write("\n")

    print("\nParameter sweep complete.")
    print(f"Results written to: {results_file}")

    # plot mdot, Pc vs expected_hp_values for each OF
    for OF in OF_range:
        OF_results = [
            case_result
            for case_result in results
            if case_result["OF"] == OF and case_result["success"]
        ]

        if not OF_results:
            print(f"No successful results for OF={OF:.3f}")
            continue

        mdot_values = [case_result["mdot"] for case_result in OF_results]
        Pc_values = [case_result["P_c"] for case_result in OF_results]
        expected_hp_values = [
            max(case_result["expected_hp_values"].values())
            for case_result in OF_results
        ]

        plt.figure(figsize=(10, 6))
        sc = plt.scatter(
            mdot_values,
            Pc_values,
            c=expected_hp_values,
            cmap='viridis',
            s=100,
            edgecolors='k'
        )
        plt.colorbar(sc, label='Expected HP')
        plt.title(f'Expected HP vs mdot and Pc for OF={OF:.3f}')
        plt.xlabel('Mass Flow Rate (kg/s)')
        plt.ylabel('Chamber Pressure (bar)')
        plt.grid(True)
        plt.savefig(os.path.join(output_path, f'expected_hp_OF_{OF:.3f}.png'))
        plt.close()


if __name__ == "__main__":
    mp.freeze_support()
    main()