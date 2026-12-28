"""
Core Turbine Generation Script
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
from scipy.optimize import least_squares, fsolve, minimize, brentq
import copy
import math
from tqdm.auto import tqdm
import dataclasses
import cadquery as cq
from cadquery.vis import show

import turbine_design.structure_functions as sf
import turbine_design.stator_functions as stf
import turbine_design.analysis_functions as af
import turbine_design.turbine_blade_gen as tbg
import turbine_design.turbine_functions as tf
import turbine_design.isentropic_relations as isentropic
import turbine_design.cea_helpers as cea_help
import turbine_design.turbine_classes as tc
import turbine_design.stage_analysis as sa
import turbine_design.stage_analysis_functions as saf

import turbine_design.tabbed_figures as tabbed_figures
import turbine_design.helpers as helpers

import turbine_design.mesh_generation as tmesh_gen

import turbine_design.stator_blade_gen as sbg
import turbine_design.moc_solver as moc_solver

import turbine_design.cad_gen as tcad_gen

## OVVERALL CONFIGURATION

yaml_path = "../Inputs/v2params.yaml"
output_table_path = "../Outputs/"

with open(yaml_path, 'r') as file:
    params = yaml.safe_load(file)

if os.path.exists(output_table_path) == False:
    os.makedirs(output_table_path)

PLOT_AT_ONCE = True # plot all together (True) or sequentially as individual windows
if PLOT_AT_ONCE:
    pw = tabbed_figures.plotWindow("Turbine Design Plots")
    # window_parent = pw.MainWindow
else:
    pw = None

USE_INPUT_GUI = True # use terminal or qt for input questions
GENERATE_ROTOR_MESH = False # generate mesh for the turbine blade
GENERATE_STATOR_MESH = False # generate mesh for the stator
GENERATE_ROTOR_CAD = False # generate CAD for the turbine blade
GENERATE_ROTOR_FLOW_DOMAIN = False # generate flow domain for the turbine blade
GENERATE_ROTOR_FLOW_DOMAIN_PERIODIC = False # generate periodic flow domain for the turbine blade
ROTOR_FUSE_BLADES_TO_HUB = False # fuse blades to hub in the CAD export
GENERATE_STATOR_CAD = False # generate CAD for the stator
GENERATE_STATOR_FLOW_DOMAIN = False # generate flow domain for the stator
PERFORM_STRUCTURE_CALCS = False # perform structure calculations
GENERATE_COLD_GAS_STATOR_CAD = False # generate CAD for the cold gas stator
GENERATE_COLD_GAS_STATOR_MESH = False # generate mesh for the cold gas stator
GENERATE_COLD_GAS_STATOR_FLOW_DOMAIN = False # generate flow domain for the cold gas stator
CADQUERY_SHOW = False # preview cadquery output

kacker_okapuu_data = af.load_kacker_okapuu_data(path_str="/KackerOkapuu/kackerokapuu.pkl")

## HOT GAS CONSTANTS

P_0 = params['S_inlet_pressure'] * params['psi_to_pa'] # [Pa]
P_e = params['S_design_exit_pressure'] * params['psi_to_pa'] # [Pa]
P_A = P_e # [Pa]
m_dot = params['S_mass_flow_rate'] * params['lbm_to_kg'] # [kg/s]
# T_0 = params['S_inlet_temperature'] # [K]
# gamma = params['S_inlet_specific_heat'] # [unitless]
# R_U = params['S_inlet_gas_constant'] # [J/(mol*K)] R universal
# m_m = params['S_inlet_molar_mass'] # [kg/mol]
num_nozzle = params['S_number_nozzles'] # [unitless]
num_cg_nozzle = params['S_num_cold_gas_nozzles'] # [unitless]

## GAS GENERATOR CHECK

fuel = params['GG_fuel']
oxidizer = params['GG_oxidizer']
fuel_temp = params['GG_fuel_inlet_temp'] * params['R_to_K']
oxidizer_temp = params['GG_oxidizer_inlet_temp'] * params['R_to_K']
of_ratio = params['GG_chamber_OF']
gg_chamber_pressure = params['GG_chamber_design_pressure'] * params['psi_to_bar']

cea_results = {}
try:
    cea_results = cea_help.get_chamber_properties(
        fuel,
        oxidizer,
        of_ratio,
        m_dot,
        gg_chamber_pressure,
        P_e / params['bar_to_pa'],
        fuel_temp,
        oxidizer_temp
    )
    units_lookup = cea_results["units"]
    print('-' * 50)
    print("\nCEA Results:")
    for key, value in cea_results.items():
        if key != "units":
            print(f"{key}: {value:.4f} {units_lookup[key]}")
    print('-' * 50)
except Exception as e:
    print(f"Error in CEA calculations: {e}")

## GAS CONSTANTS TABLE

# TODO: SAVE GAS CONSTANTS TO A TABLE

## NOZZLE CALCULATIONS

def calc_nozzle(cea_results, params):
    """
    I put this in a func so i can collapse and only keep the dataclass in scope
    """
    c_star_eff = params['GG_c_star_efficiency'] # [unitless]
    gamma = cea_results["gamma_s"]
    # c_p = gamma * R_S / (gamma - 1) # J/kgK
    c_p = cea_results["exit_CP_fr"] * 1000 # J/kgK
    # R_S = cea_results["R"]
    R_S = c_p * (gamma - 1) / gamma # J/kgK
    print(f"Calculated R_S: {R_S:.4f} J/kgK, C_p: {c_p:.4f} J/kgK, gamma: {gamma:.4f}")
    R_U = params['S_inlet_gas_constant'] # [J/(mol*K)] R universal
    T_0 = cea_results["Tc_K"]
    P_0 = cea_results["Pc_bar"] * params['bar_to_pa']
    # c_p = cea_results["CP_fr"] * 1000 # J/kgK
    m_m = cea_results["MW"] # [g/mol]
    mu = cea_results["viscosity"] * 1e-4 # [millipoise] -> [Pa-s]

    # R_S = stf.calc_R_S(R_U, m_m) # [J/(kg*K)]

    c_star = stf.calc_c_star(gamma, R_S, T_0) # [m/s]
    c_star_actual = c_star * c_star_eff # [m/s]

    rho_0 = stf.calc_rho_0(P_0, R_S, T_0) # [kg/m^3]
    v_e = stf.calc_v_e(T_0, R_S, gamma, P_e, P_0) # [m/s]

    T_throat = stf.calc_T_throat(T_0, gamma) # [K]
    P_throat = stf.calc_P_throat(P_0, gamma) # [Pa]
    rho_throat = stf.calc_rho_throat(P_throat, R_S, T_throat) # [kg/m^3]
    v_throat = stf.calc_v_throat(gamma, R_S, T_throat) # [m/s]
    # A_throat = stf.calc_A_throat(m_dot, rho_throat, v_throat) # [m^2]
    A_throat = m_dot * c_star_actual / P_0 # [m^2] using c_star_actual instead of v_throat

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

    ## PLOT NOZZLE GEOMETRY

    [X, Y, Z] = stf.plot_nozzle(A_e, A_throat, A_e, dist_n, dist_n, PLOT_AT_ONCE=PLOT_AT_ONCE, PLOT_WINDOW=pw)

    ## NOZZLE TABLE

    nozzle_table = pd.DataFrame({
        "Parameter": [
            "Inlet Total Pressure (Pa)",
            "Exit Total Pressure (Pa)",
            "Ambient Pressure (Pa)",
            "Mass Flow Rate (kg/s)",
            "Inlet Total Temperature (K)",
            "Specific Heat Ratio (unitless)",
            "Gas Constant (J/(mol*K))",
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
            R_U,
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

    nozzle_table.to_csv(f"{output_table_path}/nozzle_parameters.csv", index=False)

    eff_nozzle = tc.Nozzle(
        design_P01=P_0,
        design_T01=T_0,
        design_rho01=rho_0,
        design_P02=P_e,
        design_T02=T_e,
        design_rho02=rho_e,
        design_P1=P_0,
        design_P2=P_e,
        design_T1=T_0,
        design_T2=T_e,
        design_v2=v_e,
        design_M2=M_e,
        design_mdot=m_dot,
        design_gamma=gamma,
        design_R=R_S,
        design_c_p=c_p,
        A_throat=A_throat,
        A_exit=A_e
    )

    nozzle = tc.Nozzle(
        design_P01=P_0,
        design_T01=T_0,
        design_rho01=rho_0,
        design_P02=P_e,
        design_T02=T_e,
        design_rho02=rho_e,
        design_P1=P_0,
        design_P2=P_e,
        design_T1=T_0,
        design_T2=T_e,
        design_v2=v_e,
        design_M2=M_e,
        design_mdot=(m_dot / num_nozzle),
        design_gamma=gamma,
        design_R=R_S,
        design_c_p=c_p,
        A_throat=A_throat_n,
        A_exit=A_e_n
    )

    design_state = tc.Stator_Thermodynamic_State(
        gamma_1=gamma,
        gamma_2=gamma,
        R_1=R_S,
        R_2=R_S,
        c_p_1=c_p,
        c_p_2=c_p,
        V2=v_e,
        V2_is=v_e,
        M2=M_e,
        P1=P_0, P01=P_0, T1=T_0, T01=T_0,
        P2=P_e, P02=P_0, P02_is=P_0, T2=T_e, T2_is=T_e,
        T02=T_0, T02_is=T_0,
        mdot_1=m_dot, mdot_2=m_dot, efficiency=1, y_loss=0
    )

    print(f"Design State: {design_state}")

    stator = tc.Stator(
        design_state=design_state,
        num_blades=num_nozzle
    )

    stator.sub_params["stator_nozzle"] = nozzle
    stator.sub_params["effective_nozzle"] = eff_nozzle
    stator.sub_params["viscosity"] = mu

    return stator

stator = calc_nozzle(cea_results, params)

## TURBINE CALCULATIONS

def calc_rotor():
    rotor = tc.Rotor()
    rotor.r_2 = params['T_rotor_radius'] * params['in_to_m'] # [m]
    rotor.r_3 = rotor.r_2
    rotor.h = params['T_blade_height'] * params['mm_to_m']
    rotor.r_hub_2 = rotor.r_2 - rotor.h
    rotor.r_hub_3 = rotor.r_hub_2
    rotor.sub_params["r_disk"] = rotor.r_hub_2 - params['T_blade_disk_thickness'] / 1000.0  # Convert mm to m
    rotor.sub_params["predicted_efficiency"] = params['T_predicted_efficiency_init'] # [unitless]
    rotor.sub_params["isentropic_horsepower"] = params['T_design_power_output'] / rotor.sub_params["predicted_efficiency"] # [HP]
    rotor.sub_params["target_shaft_power_kW"] = params['T_design_power_output'] * params['hp_to_kw'] * params['T_fos_power'] # [kW]
    # rotor.sub_params["blade_solidity"] = eval(params['T_blade_solidity']) # [unitless]

    rotor.r_mean_2 = (rotor.r_2 + rotor.r_hub_2) / 2
    rotor.r_mean_3 = rotor.r_mean_2
    rotor.sub_params["target_torque"] = rotor.sub_params["isentropic_horsepower"] * 5252 / params['T_design_rpm'] * params['lbft_to_nm'] # [N*m]
    rotor.num_blades = params['T_num_blades'] # [unitless]
    rotor.sub_params["num_blades_effective"] = int(rotor.num_blades * params['T_partial_admission']) # [unitless]
    rotor.c = params['T_chord'] * params['cm_to_m'] # [m]
    rotor.blade_spacing = 2 * np.pi * rotor.r_mean_2 / rotor.num_blades # [m]
    rotor.sub_params["blade_solidity"] = rotor.c / rotor.blade_spacing # [unitless]
    rotor.sub_params["min_blade_thickness"] = 0.002 # [m] minimum blade thickness at the root
    rotor.pitch = 2 * np.pi * rotor.r_mean_2 / rotor.num_blades # [m]
    rotor.sub_params["design_rpm"] = params['T_design_rpm'] # [RPM]
    rotor.sub_params["tip_clearance"] = params['T_tip_clearance'] * params['in_to_m'] # [m]
    # rotor.area_2 = np.pi * (rotor.r_2**2 - rotor.r_hub_2**2) * (params['T_partial_admission']) # [m^2]
    # rotor.area_3 = rotor.area_2
    # stator.area_1 = rotor.area_2
    # stator.area_2 = rotor.area_2 # have to use different area because it is axial area not nozzle cross section

    v1, v2, w, u, alpha1, alpha2, beta = tf.rotor_back_calculate(
        rotor.sub_params["design_rpm"], 
        rotor.sub_params["target_torque"]/rotor.sub_params["num_blades_effective"], # note num blades cancels out so no real effect
        m_dot/rotor.sub_params["num_blades_effective"], # note num blades cancels out so no real effect
        np.deg2rad(60), # [deg] rotor exit flow angle guess
        rotor.r_mean_2,
        stator.design_state.V2
    ) # gives initial guess

    print(f"Blade Solidity: {rotor.sub_params['blade_solidity']}")
    triangle_img = tf.plot_velocity_triangles(v1, v2, u, w, w, rotor.c, 0, beta, -beta, alpha1, -alpha2, PLOT_AT_ONCE=PLOT_AT_ONCE, PLOT_WINDOW=pw, RETURN_IMAGE=True)
    triangle_img.save(f"{output_table_path}/rotor_velocity_triangle.png")
    pw.editTabTitle(-1, "Initial Guess Rotor Velocity Triangle")

    alpha_guess = np.rad2deg(alpha1) # [deg] initial guess for the rotor inlet flow angle/stator exit flow angle
    beta_guess = -np.rad2deg(beta) # [deg] initial guess for the rotor exit flow angle
    Y_R_guess = 1.4 # initial guess for rotor pressure loss coefficient (Y_R)

    stator.area_1 = stator.sub_params["effective_nozzle"].A_exit / np.cos(np.radians(alpha_guess)) # [m^2] axial area at stator exit
    stator.area_2 = stator.area_1
    rotor.area_2 = stator.area_2
    rotor.area_3 = rotor.area_2

    stage = tc.Stage(
        stator=stator,
        rotor=rotor,
        alpha2_deg=alpha_guess, beta3_deg=beta_guess,
        rpm=params['T_design_rpm'],
        Y_N=0.0, # assume no stator pressure loss
        Y_R=Y_R_guess, # initial guess for rotor pressure loss coefficient (Y_R)
        P01=stator.design_state.P01, T01=stator.design_state.T01, 
        P2=stator.design_state.P2, P3=stator.design_state.P2, # P3=P_A,
        gamma=stator.design_state.gamma_2, R=stator.design_state.R_2, cp=stator.design_state.c_p_2
    )

    # quick test of stage analysis function
    stage_result = sa._stage_eval_reduced(stage, impulse=True)

    print(f"Stage Result: {stage_result}")

    saf.print_stage_report(stage, stage_result)

    # print(f"Rotor: {stage.rotor}")
    # print(f"Stator: {stage.stator}")

    saf.plot_stage_velocity_triangles(stage, stage_result, PLOT_AT_ONCE=PLOT_AT_ONCE, PLOT_WINDOW=pw)
    pw.editTabTitle(-1, "Initial Stage Eval Rotor Velocity Triangles")

    saf.plot_ts_diagram(stage, stage_result, PLOT_AT_ONCE=PLOT_AT_ONCE, PLOT_WINDOW=pw)
    pw.editTabTitle(-1, "Initial Stage Eval T-s Diagram")

    rotor.sub_params["target_distance"] = params['T_target_passage_dist'] # [m] target passage dist
    rotor.sub_params["rounds"] = params['T_rounds'] * params['cm_to_m'] / rotor.c # rounds normalized by chord
    rotor.sub_params["te_thickness"] = rotor.sub_params["rounds"]*2*rotor.c
    rotor.beta_metal_2 = rotor.design_state.beta2
    rotor.beta_metal_3 = rotor.design_state.beta3

    def _get_geometry(rotor):    
        x_lower, y_lower, x_upper, y_upper, distances, dist_params, parameters = tbg.compute_geometry(
            rotor.c, rotor.beta_metal_2,
            rotor.sub_params["target_distance"],
            rotor.blade_spacing,
            rotor.sub_params["rounds"],
            output_excel=False, output_path=None,
            output_parameters=True
        )
        xl, yl = x_lower * rotor.c, y_lower * rotor.c
        xu, yu = x_upper * rotor.c, y_upper * rotor.c

        # same LE/TE rounding re-assignment as in the main script
        i_max, i_min = np.argmax(xu), np.argmin(xu)
        le_x, te_x = np.flipud(xu[:i_min]), np.flipud(xu[i_max:])
        le_y, te_y = np.flipud(yu[:i_min]), np.flipud(yu[i_max:])
        xu, yu = xu[i_min:i_max], yu[i_min:i_max]
        xl = np.concatenate((le_x, xl, te_x))
        yl = np.concatenate((le_y, yl, te_y))

        return xl, yl, xu, yu, distances, dist_params, parameters

    x_lower, y_lower, x_upper, y_upper, distances, dist_plot_params, parameters = _get_geometry(rotor)
    tbg.plot_blade_geometry(x_lower, y_lower, x_upper, y_upper, PLOT_AT_ONCE=PLOT_AT_ONCE, PLOT_WINDOW=pw)
    pw.editTabTitle(-1, "Initial Stage Eval Blade Geometry")

    print("Plotting distances along the blade...")
    tbg.compute_distances_and_plot(*dist_plot_params, PLOT_AT_ONCE=PLOT_AT_ONCE, PLOT_WINDOW=pw)
    pw.editTabTitle(-1, "Initial Stage Eval Blade Distances")

    nondimensional_params = sa.nondimensional_params(
        stage, stage_result, stage.rotor.r_mean_2*2, stage.stator.sub_params["viscosity"]
    )

    print(nondimensional_params)

    rho_2 = (stage.P2/(stage.R*stage_result.stator_state.T2))
    Re_ax =  rho_2* stage_result.rotor_state.w2 * stage.rotor.c / stage.stator.sub_params["viscosity"]
    print(f"Axial Relative Reynolds Number: {Re_ax:.4e}")

    thickness_dis = (np.interp(np.linspace(0, rotor.c, 100), x_upper, y_upper) - 
                     np.interp(np.linspace(0, rotor.c, 100), x_lower, y_lower))
    t_max = np.max(thickness_dis)
    print(f"Max Blade Thickness: {t_max:.4f} m")

    A_t = distances[-1] * rotor.c
    print(f"Blade Throat Area: {A_t:.4f} m^2")

    ko_loss = sa.nasa_kacker_okapuu_loss(
        ko_data=kacker_okapuu_data,
        Re=Re_ax,
        M_in=stage_result.rotor_state.M2_rel,
        M_out=stage_result.rotor_state.M3_rel,
        alpha_in_deg=stage_result.rotor_state.beta2,
        alpha_out_deg=stage_result.rotor_state.beta3,
        beta_in_deg=stage_result.rotor_state.beta2,
        beta_out_deg=stage_result.rotor_state.beta3,
        t_max=t_max,
        A_t=A_t,
        chord=rotor.c,
        axial_chord=rotor.c,
        pitch=rotor.pitch,
        k=rotor.sub_params["tip_clearance"],
        te_thickness=rotor.sub_params["te_thickness"],
        height=rotor.h,
        P_in=stage_result.rotor_state.P2,
        P_out=stage_result.rotor_state.P3,
        gamma=stage.gamma,
        rH_rT=rotor.r_hub_2/rotor.r_2,
        shrouded=False,
        use_CFM=False,
        row='rotor',
        debug=True
    )

    print("Kacker & Okapuu Loss Correlation:")
    print(ko_loss)

    print(f"LE Upper Angle: {np.rad2deg(parameters['LE_upper_angle'][0]):.4f} deg")

    Y_oblique = sa.Y_oblique(
        rotor.beta_metal_2,
        np.rad2deg(parameters['LE_upper_angle'][0]),
        rotor.design_state.beta2,
        rotor.design_state.P02_rel,
        rotor.design_state.P2,
        rotor.design_state.M2_rel,
        rotor.design_state.gamma_2
    )
    print(f"Oblique Shock Loss Coefficient: {Y_oblique:.4f}")

    rho_2 = (stage_result.rotor_state.P2/(stage.R*stage_result.rotor_state.T2))
    rho_3 = (stage_result.rotor_state.P3/(stage.R*stage_result.rotor_state.T3))
    rho_inf = rho_2
    zweifel_coeff = af.calc_zweifel_loading_coefficient(
        Ma1=stage_result.rotor_state.M2_rel,
        Ma2=stage_result.rotor_state.M3_rel,
        alpha1=np.radians(stage_result.rotor_state.beta2),
        alpha2=np.radians(stage_result.rotor_state.beta3),
        pitch=rotor.pitch,
        axial_chord=rotor.c,
        rho1_over_rho_inf=rho_2 / rho_inf,
        rho2_over_rho_inf=rho_3 / rho_inf,
        gamma=stage.gamma
    )

    print("Zweifel Loading Coefficient:")
    print(zweifel_coeff)

    # numerically solve until work = target work and Y_R matches K&O loss correlation

    def _geometry_for_loss(rotor, beta_metal_2, cache, use_geometry, approx_t_max, approx_A_t, params):
        """Return (t_max, A_t). Cheap approximations unless use_geometry=True."""
        if not use_geometry:
            return approx_t_max, approx_A_t

        key = round(float(beta_metal_2), 2) # geometry only depends on the inlet metal angle here
        if key in cache:
            return cache[key]

        rotor.beta_metal_2 = beta_metal_2
        xl, yl, xu, yu, distances, dist_plot_params, parameters = _get_geometry(rotor)

        xs = np.linspace(0, rotor.c, 100)
        t_max = float(np.max(np.interp(xs, xu, yu) - np.interp(xs, xl, yl)))
        A_t = float(distances[-1] * rotor.c)
        cache[key] = (t_max, A_t)
        return t_max, A_t

    def solve_stage(
        stator, rotor, params, ko_data, *,
        impulse=True,
        free_P3=False, # allow P3 to be adjusted
        free_beta3=False, # allow beta3 to be adjusted (ignored/forced False if impulse)
        use_geometry=False, # True = run compute_geometry each eval, False = approximate t_max / A_t
        approx_t_max=0.0035, # [m]
        approx_A_t=0.0028, # [m^2 as]
        approx_delta_beta_LE_upper=20.0, # [deg] approximate LE upper angle for Y_oblique calc
        alpha0=70.0, beta0=70.0, Y_R0=1.4,
        P3_0=None, # default: stator.design_state.P2
        power_band=(1.0, 1.3), # multiples of target power
        alpha_bounds=(40.0, 85.0), beta_bounds=(40.0, 85.0), Y_bounds=(0.0, 5.0),
        P3_bounds_frac=(0.5, 1.0), # fraction of P2
        tol_Y=1e-3, tol_mdot=1e-4,
        max_nfev=60, verbose=True,
        use_oblique_loss=True
    ):
        ds = stator.design_state
        P2 = ds.P2
        P3_0 = P2 if P3_0 is None else P3_0
        P_t_kW = rotor.sub_params["target_shaft_power_kW"]
        lo_kW, hi_kW = P_t_kW * power_band[0], P_t_kW * power_band[1]

        if impulse and free_beta3:
            print("[solve_stage] impulse=True -> beta3 is set by the velocity triangle; holding beta3 fixed.")
            free_beta3 = False

        # ---- one-time rotor setup (same as your script) ----
        rotor.sub_params["target_distance"] = params['T_target_passage_dist']
        rotor.sub_params["rounds"] = params['T_rounds'] * params['cm_to_m'] / rotor.c
        rotor.sub_params["te_thickness"] = rotor.sub_params["rounds"] * 2 * rotor.c

        # ---- variable vector bookkeeping ----
        names = ["alpha2", "Y_R"]
        x0 = [alpha0, Y_R0]
        lb = [alpha_bounds[0], Y_bounds[0]]
        ub = [alpha_bounds[1], Y_bounds[1]]
        if free_P3:
            names.append("P3"); x0.append(P3_0)
            lb.append(P3_bounds_frac[0] * P2); ub.append(P3_bounds_frac[1] * P2)
        if free_beta3:
            names.append("beta3"); x0.append(beta0)
            lb.append(beta_bounds[0]); ub.append(beta_bounds[1])
        x0 = np.array(x0, float)

        def unpack(x):
            d = dict(zip(names, x))
            return (d["alpha2"], d["Y_R"],
                    d.get("P3", P3_0), d.get("beta3", beta0))

        geom_cache, history, counter = {}, [], {"n": 0}

        def evaluate(x):
            alpha, Y_R, P3, beta3 = unpack(x)

            # areas depend on alpha (as in your script)
            stator.area_1 = stator.sub_params["effective_nozzle"].A_exit / np.cos(np.radians(alpha))
            stator.area_2 = stator.area_1
            rotor.area_2 = stator.area_2
            rotor.area_3 = rotor.area_2

            stage = tc.Stage(
                stator=stator, rotor=rotor,
                alpha2_deg=alpha, beta3_deg=beta3,
                rpm=params['T_design_rpm'],
                Y_N=0.0, Y_R=Y_R,
                P01=ds.P01, T01=ds.T01,
                P2=ds.P2, P3=P3,
                gamma=ds.gamma_2, R=ds.R_2, cp=ds.c_p_2,
            )
            res = sa._stage_eval_reduced(stage, impulse=impulse)
            rs, ss = res.rotor_state, res.stator_state

            # metal inlet angle follows the current relative flow angle
            rotor.beta_metal_2 = rs.beta2
            rotor.beta_metal_3 = rs.beta3
            t_max, A_t = _geometry_for_loss(rotor, rs.beta2, geom_cache, use_geometry,
                                            approx_t_max, approx_A_t, params)

            rho_2 = stage.P2 / (stage.R * ss.T2)
            Re_ax = rho_2 * rs.w2 * rotor.c / stator.sub_params["viscosity"]

            ko = sa.nasa_kacker_okapuu_loss(
                ko_data=ko_data, Re=Re_ax,
                M_in=rs.M2_rel, M_out=rs.M3_rel,
                alpha_in_deg=rs.beta2, alpha_out_deg=rs.beta3,
                beta_in_deg=rs.beta2, beta_out_deg=rs.beta3,
                t_max=t_max, A_t=A_t,
                chord=rotor.c, axial_chord=rotor.c, pitch=rotor.pitch,
                k=rotor.sub_params["tip_clearance"],
                te_thickness=rotor.sub_params["te_thickness"],
                height=rotor.h,
                P_in=rs.P2, P_out=rs.P3,
                gamma=stage.gamma,
                rH_rT=rotor.r_hub_2 / rotor.r_2,
                shrouded=False, use_CFM=False, row='rotor', debug=False,
            )
            return stage, res, ko

        def residuals_from(res, ko, Y_R, Y_oblique=0):
            p_kW = res.power / 1e3
            r_Y = (ko.Y + Y_oblique) - Y_R
            r_m = res.mdot_diff / res.mdot
            if p_kW < lo_kW:
                r_p = (lo_kW - p_kW) / P_t_kW
            elif p_kW > hi_kW:
                r_p = (p_kW - hi_kW) / P_t_kW
            else:
                r_p = 0.0
            return np.array([r_Y, r_m, r_p]), p_kW

        header = (f"{'it':>3} {'alpha2':>7} {'beta3':>7} {'P3[kPa]':>8} {'P01/P3':>7} {'P2/P3':>6} "
                f"{'Y_R':>7} {'Y_KO':>7} {'Y_Oblique':>11}"
                f" {'dY':>9} {'mdot_d/m':>9} {'work[kJ/kg]':>11} "
                f"{'P[kW]':>8} {'P/Pt':>5} {'eta_tt':>6}")

        def fun(x):
            counter["n"] += 1
            try:
                stage, res, ko = evaluate(x)
                if use_oblique_loss:
                    Y_oblique = sa.Y_oblique(
                        stage.rotor.beta_metal_2,
                        approx_delta_beta_LE_upper+res.rotor_state.beta2, # approx for upper surface tangent as geom computation can be expensive
                        res.rotor_state.beta2,
                        res.rotor_state.P02_rel,
                        res.rotor_state.P2,
                        res.rotor_state.M2_rel,
                        stage.gamma
                    )
                else:
                    Y_oblique = 0.0
                r, p_kW = residuals_from(res, ko, x[1], Y_oblique)
            except Exception as e: # infeasible point -> big penalty
                if verbose:
                    print(f"{counter['n']:>3}  evaluation failed at x={np.round(x, 4)}: {type(e).__name__}: {e}")
                return np.full(3, 1e3)
            alpha, Y_R, P3, beta3 = unpack(x)
            rs = res.rotor_state
            row = dict(it=counter["n"], alpha2=alpha, beta3=rs.beta3, P3=P3, Y_R=Y_R, Y_KO=ko.Y, Y_oblique=Y_oblique,
                    dY=r[0], mdot_rel=r[1], work=res.work, power_kW=p_kW, eta_tt=res.eta_tt)
            history.append(row)
            if verbose:
                if (counter["n"] - 1) % 20 == 0:
                    print(header)
                print(f"{counter['n']:>3} {alpha:7.3f} {abs(rs.beta3):7.3f} {P3/1e3:8.2f} "
                    f"{ds.P01/P3:7.3f} {P2/P3:6.3f} {Y_R:7.4f} {ko.Y:7.4f} {Y_oblique:11.4f} {r[0]:9.2e} {r[1]:9.2e} "
                    f"{res.work/1e3:11.2f} {p_kW:8.2f} {p_kW/P_t_kW:5.2f} {res.eta_tt:6.3f}")
            return r

        def jac(x):
            """Forward-difference Jacobian; evaluated quietly so the table shows only real iterates"""
            v_saved, counter_saved = verbose, counter["n"]
            f0 = np.zeros(3)
            def quiet(xx):
                try:
                    _, res, ko = evaluate(xx)
                    return residuals_from(res, ko, xx[1])[0]
                except Exception:
                    return np.full(3, 1e3)
            f0 = quiet(x)
            J = np.zeros((3, len(x)))
            for i in range(len(x)):
                h = 1e-4 * max(abs(x[i]), 1.0)
                xp = x.copy()
                xp[i] += h if x[i] + h <= ub[i] else -h
                J[:, i] = (quiet(xp) - f0) / (xp[i] - x[i])
            counter["n"] = counter_saved
            return J

        if verbose:
            print(f"Target power {P_t_kW:.2f} kW, accepted band [{lo_kW:.2f}, {hi_kW:.2f}] kW | "
                f"free vars: {names} | impulse={impulse} | geometry={'computed' if use_geometry else 'approx'}")

        sol = least_squares(fun, x0, jac=jac, bounds=(lb, ub),
                            x_scale=np.array([10.0, 1.0] + ([0.1 * P2] if free_P3 else []) +
                                            ([10.0] if free_beta3 else [])),
                            max_nfev=max_nfev, xtol=1e-10, ftol=1e-10, gtol=1e-10)

        # final evaluation at the solution
        stage, res, ko = evaluate(sol.x)
        r, p_kW = residuals_from(res, ko, sol.x[1])
        converged = (abs(r[0]) < tol_Y) and (abs(r[1]) < tol_mdot) and (lo_kW <= p_kW <= hi_kW)

        if verbose:
            print("\n" + ("CONVERGED" if converged else "NOT CONVERGED (best point shown)"))
            print(f"  {dict(zip(names, np.round(sol.x, 5)))}")
            print(f"  Y_KO={ko.Y:.4f}  dY={r[0]:.2e}  mdot_diff/mdot={r[1]:.2e}  "
                f"power={p_kW:.2f} kW ({p_kW/P_t_kW:.2f}x target)")
            if not converged:
                print("Not enough DOFs")

        return dict(stage=stage, result=res, ko_loss=ko, x=dict(zip(names, sol.x)),
                    converged=converged, history=history, solver=sol)

    out = solve_stage(stator, rotor, params, kacker_okapuu_data,
                  impulse=True, free_P3=True, free_beta3=False,
                  use_geometry=False, alpha0=alpha_guess, beta0=beta_guess,
                  verbose=True)
    stage, stage_result = out["stage"], out["result"]
    saf.print_stage_report(stage, stage_result)

    # get blade geometry for final solution
    x_lower, y_lower, x_upper, y_upper, distances, dist_plot_params, parameters = _get_geometry(rotor)
    tbg.plot_blade_geometry(x_lower, y_lower, x_upper, y_upper, PLOT_AT_ONCE=PLOT_AT_ONCE, PLOT_WINDOW=pw)
    pw.editTabTitle(-1, "Final Stage Eval Blade Geometry")
    tbg.compute_distances_and_plot(*dist_plot_params, PLOT_AT_ONCE=PLOT_AT_ONCE, PLOT_WINDOW=pw)
    pw.editTabTitle(-1, "Final Stage Eval Blade Distances")

    rotor.blade_geometries = [
        {"x_lower": x_lower, "y_lower": y_lower, "x_upper": x_upper, "y_upper": y_upper, "distances": distances, "parameters": parameters}
    ]
    rotor.sub_params["final_t_max"] = float(np.max(np.interp(np.linspace(0, rotor.c, 100), x_upper, y_upper) - np.interp(np.linspace(0, rotor.c, 100), x_lower, y_lower)))
    rotor.sub_params["A_t"] = rotor.blade_geometries[0]["distances"][-1]*rotor.c

    # velocity triangles and T-s diagram for final solution
    saf.plot_stage_velocity_triangles(stage, stage_result, PLOT_AT_ONCE=PLOT_AT_ONCE, PLOT_WINDOW=pw)
    pw.editTabTitle(-1, "Final Stage Eval Rotor Velocity Triangles")
    saf.plot_ts_diagram(stage, stage_result, PLOT_AT_ONCE=PLOT_AT_ONCE, PLOT_WINDOW=pw)
    pw.editTabTitle(-1, "Final Stage Eval T-s Diagram")

    rotor.design_state = stage_result.rotor_state
    stator.design_state = stage_result.stator_state

    stator.design_state.alpha_1 = 0
    stator.design_state.alpha_2 = stage.alpha2_deg
    stator.alpha_metal_1 = 0
    stator.alpha_metal_2 = stage.alpha2_deg

    # plot on smith chart
    nd = sa.nondimensional_params(stage, stage_result, mu=stator.sub_params["viscosity"])
    flow_coefficient = nd["flow_factor_2"]
    stage_loading = nd["stage_loading"]

    # euler eqn
    # delta_h0 = stage.

    with open(f"component_data/smith_chart_data.json", "r") as f:
        bands = json.load(f)

    fig, ax = plt.subplots(figsize=(9, 6))

    for band in bands:
        x = [p["x"] for p in band["points"]]
        y = [p["y"] for p in band["points"]]
        ax.plot(x, y, color=band["color"], label=band["name"])
    ax.plot(flow_coefficient, stage_loading, "ro", label="Current Stage")


    ax.set_xlabel(r"Flow coefficient, $V_{ax}/U$")
    ax.set_ylabel(r"Stage loading, $\Delta h_0/U^2$")
    ax.set_title("Total-to-Total Efficiency Bands")
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.legend(title="Total-to-Total Efficiency", bbox_to_anchor=(1.02, 1), loc="upper left")
    ax.set_aspect("auto")
    fig.tight_layout()
    if PLOT_AT_ONCE:
        pw.addPlot("Smith Chart", fig)
    else:
        plt.show()

    return stage, stage_result, rotor, stator


stage, stage_result, rotor, stator = calc_rotor()



def plan_rotor_geom():
    if True:
        xu = rotor.blade_geometries[0]["x_upper"]
        yu = rotor.blade_geometries[0]["y_upper"]
        xl = rotor.blade_geometries[0]["x_lower"]
        yl = rotor.blade_geometries[0]["y_lower"]

        print("Upper endpoints:")
        print((xu[0], yu[0]), (xu[-1], yu[-1]))

        print("Lower endpoints:")
        print((xl[0], yl[0]), (xl[-1], yl[-1]))

        print("Endpoint distances:")
        print("First-first:", np.hypot(xu[0] - xl[0], yu[0] - yl[0]))
        print("First-last:", np.hypot(xu[0] - xl[-1], yu[0] - yl[-1]))
        print("Last-first:", np.hypot(xu[-1] - xl[0], yu[-1] - yl[0]))
        print("Last-last:", np.hypot(xu[-1] - xl[-1], yu[-1] - yl[-1]))

    if min(rotor.blade_geometries[0]["x_upper"]) < min(rotor.blade_geometries[0]["x_lower"]):
        # add first and last point of upper surface to lower surface to ensure proper mesh generation
        rotor.blade_geometries[0]["x_lower"] = np.concatenate(([rotor.blade_geometries[0]["x_upper"][0]], rotor.blade_geometries[0]["x_lower"], [rotor.blade_geometries[0]["x_upper"][-1]]))
        rotor.blade_geometries[0]["y_lower"] = np.concatenate(([rotor.blade_geometries[0]["y_upper"][0]], rotor.blade_geometries[0]["y_lower"], [rotor.blade_geometries[0]["y_upper"][-1]]))
    else:
        # add first and last point of lower surface to upper surface to ensure proper mesh generation
        rotor.blade_geometries[0]["x_upper"] = np.concatenate(([rotor.blade_geometries[0]["x_lower"][0]], rotor.blade_geometries[0]["x_upper"], [rotor.blade_geometries[0]["x_lower"][-1]]))
        rotor.blade_geometries[0]["y_upper"] = np.concatenate(([rotor.blade_geometries[0]["y_lower"][0]], rotor.blade_geometries[0]["y_upper"], [rotor.blade_geometries[0]["y_lower"][-1]]))

    mesh_data = {
        "x_lower": rotor.blade_geometries[0]["x_lower"].tolist(),
        "y_lower": rotor.blade_geometries[0]["y_lower"].tolist(),
        "x_upper": rotor.blade_geometries[0]["x_upper"].tolist(),
        "y_upper": rotor.blade_geometries[0]["y_upper"].tolist(),
    }
    with open(f"{output_table_path}rotor_mesh_data.json", "w") as f:
        json.dump(mesh_data, f)

    fig = plt.figure(figsize=(8, 6))
    plt.plot(rotor.blade_geometries[0]["x_lower"], rotor.blade_geometries[0]["y_lower"], label="Lower Surface")
    plt.plot(rotor.blade_geometries[0]["x_upper"], rotor.blade_geometries[0]["y_upper"], label="Upper Surface")
    plt.title("Rotor Blade Geometry")
    plt.xlabel("x [m]")
    plt.ylabel("y [m]")
    plt.axis("equal")
    plt.grid(True)
    plt.legend()

    if PLOT_AT_ONCE:
        pw.addPlot("Rotor Blade Geometry", fig)
    else:
        plt.show()

    if GENERATE_ROTOR_MESH:
        try: 
            plan = tmesh_gen.plan_cascade(
                x_upper=rotor.blade_geometries[0]["x_upper"], y_upper=rotor.blade_geometries[0]["y_upper"],
                x_lower=rotor.blade_geometries[0]["x_lower"], y_lower=rotor.blade_geometries[0]["y_lower"],
                spacing=rotor.blade_spacing, n_blades_visible=params['T_rotor_mesh_blades_visible']
            )
            rmesh_fig, rmsh_ax = tmesh_gen.preview_domain(plan, save_path=os.path.join(output_table_path, "rotor_domain_preview.png"))
        
            if PLOT_AT_ONCE:
                pw.addPlot("Rotor Domain Preview", rmesh_fig)
            else:
                plt.show()
                
            tmesh_gen.build_cascade_mesh(
                x_upper=rotor.blade_geometries[0]["x_upper"], y_upper=rotor.blade_geometries[0]["y_upper"],
                x_lower=rotor.blade_geometries[0]["x_lower"], y_lower=rotor.blade_geometries[0]["y_lower"],
                spacing=rotor.blade_spacing,
                n_blades_visible=params['T_rotor_mesh_blades_visible'],
                mesh_filename="rotor_domain_cascade.msh",
                output_folder=output_table_path,
            )
        except Exception as e:
            print(f"Error occurred while generating mesh: {e}")

    if GENERATE_ROTOR_CAD:
        try:
            print(f"R_m: {rotor.r_mean_2}, R_hub: {rotor.r_hub_2}, R_tip: {rotor.r_2}, R_disk: {rotor.sub_params['r_disk']}")
            print(f"Blade Height: {rotor.h}, Blade thickness: {rotor.sub_params['final_t_max']}")
            print(f"Blade chord: {rotor.c}, Num Blades: {rotor.num_blades}")

            cfg = tcad_gen.BladeDiskConfig(
                x_upper=rotor.blade_geometries[0]["x_upper"], y_upper=rotor.blade_geometries[0]["y_upper"], 
                x_lower=rotor.blade_geometries[0]["x_lower"], y_lower=rotor.blade_geometries[0]["y_lower"],
                r_m=rotor.r_mean_2, r_hub=rotor.r_hub_2, r_tip=rotor.r_2-rotor.sub_params['tip_clearance'], r_disk=rotor.sub_params['r_disk'],
                num_blades=rotor.num_blades, # num_blades,
                method="constant",
                at_specified_points=False,
                hub_width_factor=1.05,
                fuse_blades_to_hub=ROTOR_FUSE_BLADES_TO_HUB,
                output_path=f"{output_table_path}/turbine_rotor.step",
                also_export_stl=False,
            )
            rotor_cad = tcad_gen.generate_bladed_disk(cfg)

            if CADQUERY_SHOW:
                show(rotor_cad, title="Rotor CAD")

            if GENERATE_ROTOR_FLOW_DOMAIN:
                rotor_fcfg = tcad_gen.FlowDomainConfig(blisk=cfg, inlet_extension=0, outlet_extension=0.0, tip_extension=rotor.sub_params['tip_clearance'])
                rotor_fcfg.output_path = f"{output_table_path}/rotor_flow_domain.step"
                rotor_fcfg.fuse_sectors = True
                tcad_gen.generate_flow_domain(rotor_fcfg)

            if GENERATE_ROTOR_FLOW_DOMAIN_PERIODIC:
                rotor_fcfg = tcad_gen.FlowDomainConfig(blisk=cfg, inlet_extension=0, outlet_extension=0.0, tip_extension=rotor.sub_params['tip_clearance'])
                rotor_fcfg.output_path = f"{output_table_path}/rotor_flow_domain_periodic.step"
                rotor_fcfg.fuse_sectors = True
                rotor_fcfg.periodic_blades = 4
                tcad_gen.generate_flow_domain(rotor_fcfg)

            pass
        except Exception as e:
            print(f"Error occurred while generating cad: {e}")

plan_rotor_geom()

## Stator Profile Generation

def plan_stator_geom():
    stator.r_2 = rotor.r_2
    stator.r_hub_2 = rotor.r_hub_2
    stator.r_hub_1 = stator.r_hub_2
    stator.r_1 = stator.r_2
    stator.h = stator.r_2 - stator.r_hub_2
    stator.r_mean_1 = (stator.r_1 + stator.r_hub_1) / 2
    stator.r_mean_2 = (stator.r_2 + stator.r_hub_2) / 2
    stator.sub_params["alpha_stator_throat"] = params['S_throat_turning_fraction'] * stator.design_state.alpha_2
    stator.sub_params["throat_width"] = stator.sub_params["stator_nozzle"].A_throat / stator.h
    stator.sub_params["throat_radius"] = stator.sub_params["throat_width"] / 2
    stator.sub_params["le_edge_thickness"] = params['S_leading_edge_thickness']

    print(f"Stator Attributes: ")
    print(stator)
    print(f"Stator Sub-Params: ")
    for k, v in stator.sub_params.items():
        print(f"\t- {k}: {v}")

    stator_res = moc_solver.design_nozzle(
        h_i = stator.sub_params["throat_width"],
        M_i = 1.05,
        M_e = stator.sub_params["stator_nozzle"].design_M2,
        theta_i_deg = stator.sub_params["alpha_stator_throat"],
        theta_e_deg = stator.design_state.alpha_2,
        r_i = stator.sub_params["throat_radius"],
        n_data = 100,
        gamma = stator.design_state.gamma_2,
    )

    stator.sub_params["exit_height"] = abs(stator_res.upper_with_extension[-1, 1] - stator_res.lower[-1, 1])
    stator.sub_params["te_thickness"] = params['S_trailing_edge_thickness']
    stator.blade_spacing = 2 * np.pi * stator.r_mean_2 * params['T_partial_admission'] / stator.num_blades # [m]
    stator.blade_spacing = stator.sub_params["exit_height"] + stator.sub_params["te_thickness"]  
    print(f"Stator blade spacing: {stator.blade_spacing:.6f} m (exit height: {stator.sub_params['exit_height']:.6f} m)")

    available_stator_exit_area = params['T_partial_admission'] * np.pi * (stator.r_2**2 - stator.r_hub_2**2) # [m^2]
    if available_stator_exit_area < stator.sub_params["stator_nozzle"].A_exit:
        print(f"Warning: Available stator exit area ({available_stator_exit_area:.6f} m^2) is less than required exit area ({stator.sub_params['stator_nozzle'].A_exit:.6f} m^2). Unable to fit stator blades in the available area.")
    else:
        print(f"Available stator exit area ({available_stator_exit_area:.6f} m^2) is sufficient for required exit area ({stator.sub_params['stator_nozzle'].A_exit:.6f} m^2). Proceeding with stator design.")

    stator.sub_params["le_dist"] = params['S_leading_edge_dist_frac'] * (max(stator_res.upper_with_extension[:, 0]) - min(stator_res.upper_with_extension[:, 0]))
    stator.sub_params['bezier_tension'] = params['S_bezier_tension']

    img = moc_solver.plot_nozzle(stator_res, True, "Stator Nozle Design", PLOT_AT_ONCE=PLOT_AT_ONCE, PLOT_WINDOW=pw, RETURN_IMAGE=True)
    img.save(f"{output_table_path}stator_nozzle_design.png")

    # plot of annulus 
    theta_arc = np.linspace(0, 2 * np.pi, 100)

    # offsets = [0, stator_blade_spacing/mean_radius, np.pi, np.pi + stator_blade_spacing/mean_radius]
    nozzle_arc_angle = stator.blade_spacing/stator.r_mean_2
    offsets = [i * nozzle_arc_angle for i in range(num_nozzle // 2)]
    offsets = offsets + [np.pi + o for o in offsets]
    print("Generating stator exits at locations:")
    for i in range(len(offsets)):
        print(f"\t- Location {i}: {offsets[i]}")

    plt.figure()
    x_circ = stator.r_mean_2 * np.cos(theta_arc)
    y_circ = stator.r_mean_2 * np.sin(theta_arc)
    plt.plot(x_circ, y_circ, 'k--', label='Mean Radius')

    hg_stator_arc_thetas = np.linspace(0, stator.sub_params["exit_height"] / stator.r_mean_2, 100)
    for i, offset in enumerate(offsets):
        color = ['m', 'r', 'b', 'g'][i]
        radial_factor = (1.05 + i * 0) # in case want to adjust
        x_stator_arc = radial_factor * stator.r_mean_2 * np.cos(hg_stator_arc_thetas + offset)
        y_stator_arc = radial_factor * stator.r_mean_2 * np.sin(hg_stator_arc_thetas + offset)
        plt.plot(x_stator_arc, y_stator_arc, f'{color}--', markersize=5, label=f'Stator Exit Arc {i+1}')
    plt.axis('equal')
    plt.title('Stator Exit Arc at Mean Radius')
    plt.xlabel('X (m)')
    plt.ylabel('Y (m)')
    plt.legend()
    if PLOT_AT_ONCE:
        pw.addPlot("Stator Exit Arc", plt.gcf())
    else:
        plt.show()

    # check kantrowitz limit
    inlet_area_rotor = rotor.sub_params["A_t"] * rotor.h
    mass_flow_per_rotor = stator.design_state.mdot_2 / (rotor.num_blades * (nozzle_arc_angle * num_nozzle / (2 * np.pi))) # effective num blades
    k_lim = af.kantrowitz_limit(rotor.design_state.M2_rel, rotor.design_state.gamma_2)
    A_ratio_effective = isentropic.calc_A_ratio(rotor.design_state.M2_rel, rotor.design_state.gamma_2)
    A_t_effective = isentropic.calc_A_from_mdot(rotor.design_state.gamma_2, rotor.design_state.M2_rel, mass_flow_per_rotor, rotor.design_state.P02_rel, rotor.design_state.T02_rel, rotor.design_state.R_2)
    A_0_effective = A_t_effective / A_ratio_effective
    rotor_A_ratio = inlet_area_rotor / A_0_effective

    print(f"Rotor A ratio: {rotor_A_ratio} vs Kantrowitz limit: {k_lim}")
    print(f"mass flow per rotor: {mass_flow_per_rotor}, A_t_effective: {A_t_effective}, A_0_effective: {A_0_effective}, inlet area rotor: {inlet_area_rotor}")

    try:
        st = sbg.design_quadratic_stator(
            h_i=stator.sub_params["throat_width"], 
            M_i=1.05, 
            M_e=stator.sub_params['stator_nozzle'].design_M2, 
            theta_i_deg=stator.sub_params['alpha_stator_throat'],
            theta_e_deg=stator.design_state.alpha_2, 
            r_i=stator.sub_params['throat_radius'],
            r_le=stator.sub_params['le_edge_thickness'],
            s=stator.blade_spacing, 
            le_dist=stator.sub_params['le_dist'],
            half_angle=45,
            N=num_nozzle, n_data=100, 
            gamma=stator.design_state.gamma_2)
        sbg.print_stator_report(st)
        stator_fig, stator_ax = sbg.plot_cascade(st, show_net=False)
        x_upper, y_upper, x_lower, y_lower = sbg.get_stator_upper_lower(st)

        stator_data = {
            "x_upper": x_upper.tolist(),
            "y_upper": y_upper.tolist(),
            "x_lower": x_lower.tolist(),
            "y_lower": y_lower.tolist()
        }

        stator.blade_geometries = [
            tc.BladeGeometry(
                x_lower=x_lower, y_lower=y_lower,
                x_upper=x_upper, y_upper=y_upper,
            )
        ]

        stator.c = max(stator.blade_geometries[0].x_upper) - min(stator.blade_geometries[0].x_lower)

        with open(f"{output_table_path}stator_mesh_data.json", "w") as f:
            json.dump(stator_data, f)

        if PLOT_AT_ONCE:
            pw.addPlot("Stator Cascade Design", stator_fig)
        else:
            plt.show()
        stator_fig.savefig(f"{output_table_path}stator_cascade_design.png", dpi=300)

        s_dist_fig, s_dist_ax, s_x, s_A = sbg.plot_area_dist(st)
        if PLOT_AT_ONCE:
            pw.addPlot("Stator Area Distribution", s_dist_fig)
        else:
            plt.show()
        s_dist_fig.savefig(f"{output_table_path}stator_area_distribution.png", dpi=300)

        if GENERATE_STATOR_MESH:
            plan = tmesh_gen.plan_cascade(
                x_upper=stator_data["x_upper"], y_upper=stator_data["y_upper"],
                x_lower=stator_data["x_lower"], y_lower=stator_data["y_lower"],
                spacing=stator.blade_spacing, n_blades_visible=2,
            )
            smesh_fig, smesh_ax = tmesh_gen.preview_domain(plan, save_path=os.path.join(output_table_path, "domain_preview.png"))

            if PLOT_AT_ONCE:
                pw.addPlot("Stator Domain Preview", smesh_fig)
            else:
                plt.show()

            tmesh_gen.build_cascade_mesh(
                x_upper=stator_data["x_upper"], y_upper=stator_data["y_upper"],
                x_lower=stator_data["x_lower"], y_lower=stator_data["y_lower"],
                spacing=stator.blade_spacing,
                n_blades_visible=2,
                mesh_filename=f"stator_domain_cascade.msh",
                output_folder=output_table_path,
            )


        if GENERATE_STATOR_CAD:
            offsets = [i * 
                        stator.blade_spacing/stator.r_mean_2 
                        for i in range(num_nozzle // 2 + 1)] # i add 1 b/c the num nozzles is num exit passages so needs another blade to make passage
            offsets = offsets + [np.pi + o for o in offsets]
            print("Generating stator exits at locations:")
            for i in range(len(offsets)):
                print(f"\t- Location {i}: {offsets[i]}")

            stator.sub_params["r_disk"] = stator.r_hub_2 - params['T_blade_disk_thickness'] / 1000.0  # Convert mm to m
            stator_cfg = tcad_gen.BladeDiskConfig(
                x_upper=np.array(stator_data["x_upper"]), y_upper=np.array(stator_data["y_upper"]),
                x_lower=np.array(stator_data["x_lower"]), y_lower=np.array(stator_data["y_lower"]),
                r_m=stator.r_mean_2, r_hub=stator.r_hub_2, r_tip=stator.r_2, r_disk=stator.sub_params["r_disk"],
                hub_width_factor=1.0005,
                num_blades=num_nozzle,
                at_specified_points=True,
                specified_points=np.rad2deg(offsets),
                method="wrap",
                fuse_blades_to_hub=True,
                also_export_stl=True,
                output_path=f"{output_table_path}/stator_cad.step",
            )
            stator_cad = tcad_gen.generate_bladed_disk(stator_cfg)

            if CADQUERY_SHOW:
                show(stator_cad, title="Stator CAD Model")

            if GENERATE_STATOR_FLOW_DOMAIN:
                passage_map = []
                for i in range(num_nozzle // 2):
                    passage_map.append(1)
                passage_map = passage_map + [0] + passage_map + [0]  # Add 0s for the two extra blades to close the passage
                stator_fcfg = tcad_gen.FlowDomainConfig(blisk=stator_cfg, inlet_extension=0, outlet_extension=0.0, tip_extension=0.0)
                stator_fcfg.output_path = f"{output_table_path}/stator_flow_domain.step"
                stator_fcfg.fuse_sectors = True
                stator_fcfg.passage_map = passage_map
                tcad_gen.generate_flow_domain(stator_fcfg)


        if True:
            temp_st = sbg.design_quadratic_stator(
                h_i=stator.sub_params["throat_width"], 
                M_i=1.05,
                M_e=stator.sub_params['stator_nozzle'].design_M2, 
                theta_i_deg=0,
                theta_e_deg=0, 
                r_i=stator.sub_params['throat_radius'],
                r_le=stator.sub_params['le_edge_thickness'],
                s=stator.blade_spacing, 
                le_dist=stator.sub_params['le_dist'],
                half_angle=45,
                N=num_nozzle, n_data=100, 
                gamma=stator.design_state.gamma_2)
            temp_x_upper, temp_y_upper, temp_x_lower, temp_y_lower = sbg.get_stator_upper_lower(temp_st)

            temp_y_upper_shifted = -temp_y_upper
            temp_y_lower_shifted = temp_y_upper
            with open(f"{output_table_path}nozzle_upper_profile.csv", "w") as f:
                for x, y in zip(temp_x_upper, temp_y_upper_shifted):
                    f.write(f"{x:.6f}, {y:.6f}\n")

            fig = plt.figure(figsize=(8, 6))
            plt.plot(temp_x_upper, temp_y_upper_shifted, label="Upper Surface")
            plt.plot(temp_x_upper, temp_y_lower_shifted, label="Lower Surface")
            plt.title("Stator Nozzle Upper and Lower Surfaces")
            plt.xlabel("x [m]")
            plt.ylabel("y [m]")
            plt.axis("equal")
            plt.grid(True)
            plt.legend()

            if PLOT_AT_ONCE:
                pw.addPlot("Stator Nozzle Upper and Lower Surfaces", fig)
            else:
                plt.show()
    except Exception as e:
        print(f"Error occurred while designing stator: {e}")

plan_stator_geom()

# ccold gas stator

def calc_cold_gas_stator():
    RPM_GG_Start = params['P_RPM_GG_Start']
    P0_Cold_Gas = params['P0_Cold_Gas'] * params['psi_to_pa'] # [Pa]
    T_Tank_Cold_Gas = params['T0_Cold_Gas'] # K
    T0_Cold_Gas = af.RegulatorOutletTemperature(
        gas='Nitrogen',
        P_in=params['P_Tank_Cold_Gas'],
        T_in=T_Tank_Cold_Gas,
        P_out=params['P0_Cold_Gas']
    )
    print("T0_Cold_Gas:", T0_Cold_Gas)
    
    gamma_N = params['gamma_N2']
    R_N = params['R_N2'] # J/kg-K

    power_cold_gas = params['P_Power_GG_Start'] * params['T_fos_power'] # [kW]

    # Calculate exit mach from pressure ratio
    Pe_solution = params['S_cg_design_exit_pressure'] * params['psi_to_pa'] # [Pa]
    Me_solution = isentropic.calc_M_from_P0_P_ratio(P0_Cold_Gas/Pe_solution, gamma_N)
    print(f"Calculated exit Mach number for stator: {Me_solution}")
    print(f"Exit pressure for CG stator: {Pe_solution} Pa")
    T2_solution = T0_Cold_Gas / isentropic.calc_T0_T_ratio(Me_solution, gamma_N)
    print(f"Exit temperature for CG stator: {T2_solution} K")

    blade_vel = RPM_GG_Start * 2 * np.pi / 60 * stator.r_mean_2
    print(f"Blade velocity: {blade_vel} m/s")

    v = Me_solution * np.sqrt(gamma_N * R_N * T2_solution)
    alpha2_rad = brentq(lambda a: v*np.sin(a) - blade_vel - np.tan(np.radians(rotor.beta_metal_2))*v*np.cos(a), -np.pi/2, np.pi/2)
    alpha2_deg = np.degrees(alpha2_rad)
    print(f"Calculated exit flow angle for stator: {alpha2_deg} degrees")
    w = np.sqrt((v * np.cos(alpha2_rad) - blade_vel)**2 + (v * np.sin(alpha2_rad))**2)

    print(f"Exit velocity v: {v} m/s")
    print(f"Exit velocity w: {w} m/s")

    cg_stator = tc.Stator(
        r_1=stator.r_1, r_hub_1=stator.r_hub_1,
        r_2=stator.r_2, r_hub_2=stator.r_hub_2,
        h=stator.h, num_blades=params['S_num_cold_gas_nozzles'],
        area_1=stator.area_1, area_2=stator.area_2,
        alpha_metal_1=0.0, alpha_metal_2=stator.design_state.alpha_2
    )

    cg_stator.design_state = tc.Stator_Thermodynamic_State(
        P01=P0_Cold_Gas, T01=T0_Cold_Gas,
        gamma_1=gamma_N, R_1=R_N, c_p_1=isentropic.calculate_cp(gamma_N, R_N),
        gamma_2=gamma_N, R_2=R_N, c_p_2=isentropic.calculate_cp(gamma_N, R_N),
        alpha_1=0.0, alpha_2=stator.design_state.alpha_2,
        M1=0.0, M2=Me_solution,
        V2=v, V2_is=v,
        T2=T2_solution, T2_is=T2_solution,
        P2=Pe_solution, P2_is=Pe_solution,
    )

    print(f"Cold gas stator init:")
    print(cg_stator)
    
    def _mu_sutherland_N2(T):
        # N2: mu_ref = 1.781e-5 Pa s @ 300.55 K, S = 111 K
        return 1.781e-5 * (T / 300.55) ** 1.5 * (300.55 + 111.0) / (T + 111.0)
    
    
    def size_cold_gas_stator(
        cg_stator, rotor, ko_data, *,
        P01, T01, P2, # stator inlet stagnation state and (fixed) stator exit static pressure
        gamma, R, cp=None,
        rpm, # startup RPM (NOT the design rpm)
        alpha2_deg, # stator exit flow angle (fixed)
        beta3_deg, # rotor exit relative angle (fixed; set by triangle in impulse mode)
        t_max, A_t, # fixed rotor geometry values for the loss model (from the converged hot design)
        target_power_kW, # power_cold_gas (FOS already applied)
        mu=None, # N2 viscosity [Pa s]; default Sutherland at stator exit static T
        impulse=True,
        use_oblique_loss=True, approx_delta_beta_LE_upper=20.0,
        Y_R0=1.4, Y_relax=0.7, # initial Y_R (use the hot-design converged value) and fixed-point relaxation
        n_nozzles=None, # optional: reports throat area / diameter per nozzle
        mdot0=0.05, # [kg/s] first probe; then scaled to the target (power ~ linear in mdot)
        tol_power=1e-4, tol_Y=1e-6, max_iter=30, max_inner=40,
        verbose=True,
    ):
        cp = gamma * R / (gamma - 1.0) if cp is None else cp
        rotor_cg = copy.copy(rotor)    # shallow copy: the hot-design rotor's areas are not overwritten
        rotor_At = rotor.blade_geometries[0]["distances"][-1]*rotor.c
    
        #  fixed stator exit state (isentropic from P01, T01 to P2) 
        Me = np.sqrt(2.0 / (gamma - 1.0) * ((P01 / P2) ** ((gamma - 1.0) / gamma) - 1.0))
        T_e = T01 / (1.0 + 0.5 * (gamma - 1.0) * Me**2)
        v_e = Me * np.sqrt(gamma * R * T_e)
        rho_e = P2 / (R * T_e)
        AR = isentropic.calc_A_ratio(Me, gamma)
        if Me < 1.0 and verbose:
            print(f"[warn] Me={Me:.3f} < 1: exit is subsonic, A* is the equivalent sonic area (throat not choked).")
        if verbose:
            print(f"Stator exit: Me={Me:.4f}  T_e={T_e:.2f} K  v_e={v_e:.2f} m/s  rho_e={rho_e:.4f} kg/m^3  "
                f"A_exit/A*={AR:.4f}  P01/P2={P01/P2:.3f}")
            print(f"Target power {target_power_kW:.2f} kW @ {rpm:.0f} rpm | fixed: alpha2={alpha2_deg:.2f}, "
                f"beta3={beta3_deg:.2f}, t_max={t_max:.4f} m, A_t={A_t:.4f}\n")
    
        mu_use = _mu_sutherland_N2(T_e) if mu is None else mu
        state = {"Y_R": Y_R0}
        history = []
    
        def eval_mdot(mdot):
            A_exit = mdot / (rho_e * v_e)
            cg_stator.area_1 = A_exit / np.cos(np.radians(alpha2_deg)) # same convention as the hot design
            cg_stator.area_2 = cg_stator.area_1
            rotor_cg.area_2 = cg_stator.area_2
            rotor_cg.area_3 = rotor_cg.area_2
    
            Y_R = state["Y_R"]
            for k in range(max_inner):
                stage = tc.Stage(
                    stator=cg_stator, rotor=rotor_cg,
                    alpha2_deg=alpha2_deg, beta3_deg=beta3_deg,
                    rpm=rpm, Y_N=0.0, Y_R=Y_R,
                    P01=P01, T01=T01, P2=P2, P3=P2,        # impulse: P3 = P2
                    gamma=gamma, R=R, cp=cp,
                )
                res = sa._stage_eval_reduced(stage, impulse=impulse)
                rs, ss = res.rotor_state, res.stator_state
    
                Re_ax = (P2 / (R * ss.T2)) * rs.w2 * rotor_cg.c / mu_use
                ko = sa.nasa_kacker_okapuu_loss(
                    ko_data=ko_data, Re=Re_ax,
                    M_in=rs.M2_rel, M_out=rs.M3_rel,
                    alpha_in_deg=rs.beta2, alpha_out_deg=rs.beta3,
                    beta_in_deg=rs.beta2, beta_out_deg=rs.beta3,
                    t_max=t_max, A_t=rotor_At,
                    chord=rotor_cg.c, axial_chord=rotor_cg.c, pitch=rotor_cg.pitch,
                    k=rotor_cg.sub_params["tip_clearance"],
                    te_thickness=rotor_cg.sub_params["te_thickness"],
                    height=rotor_cg.h,
                    P_in=rs.P2, P_out=rs.P3,
                    gamma=gamma,
                    rH_rT=rotor_cg.r_hub_2 / rotor_cg.r_2,
                    shrouded=False, use_CFM=False, row='rotor', debug=False,
                )
                Y_obl = 0.0
                if use_oblique_loss:
                    Y_obl = sa.Y_oblique(
                        rotor_cg.beta_metal_2,
                        approx_delta_beta_LE_upper + rs.beta2,
                        rs.beta2, rs.P02_rel, rs.P2, rs.M2_rel, gamma,
                    )
                Y_target = ko.Y + Y_obl
                dY = Y_target - Y_R
                if abs(dY) < tol_Y:
                    break
                Y_R = Y_R + Y_relax * dY
            state["Y_R"] = Y_R
            return stage, res, ko, Y_obl, Y_R, dY, A_exit
    
        header = (f"{'it':>3} {'mdot[g/s]':>10} {'A*[mm2]':>9} {'Aexit[mm2]':>10} {'beta2':>7} {'beta3':>7} "
                f"{'P01/P2':>7} {'Y_R':>7} {'Y_KO':>7} {'Y_obl':>7} {'dY':>8} {'mdot_d/m':>9} "
                f"{'work[kJ/kg]':>11} {'P[kW]':>8} {'P/Pt':>6} {'eta_tt':>6}")
    
        def run(mdot, it):
            stage, res, ko, Y_obl, Y_R, dY, A_exit = eval_mdot(mdot)
            P_kW = res.power / 1e3
            rs = res.rotor_state
            row = dict(it=it, mdot=mdot, A_star=A_exit / AR, A_exit=A_exit, Y_R=Y_R, Y_KO=ko.Y, Y_obl=Y_obl,
                    dY=dY, mdot_rel=res.mdot_diff / res.mdot, work=res.work, power_kW=P_kW, eta_tt=res.eta_tt)
            history.append(row)
            if verbose:
                if it == 1:
                    print(header)
                print(f"{it:>3} {mdot*1e3:10.3f} {A_exit/AR*1e6:9.3f} {A_exit*1e6:10.3f} {rs.beta2:7.3f} {abs(rs.beta3):7.3f} "
                    f"{P01/P2:7.3f} {Y_R:7.4f} {ko.Y:7.4f} {Y_obl:7.4f} {dY:8.1e} {row['mdot_rel']:9.1e} "
                    f"{res.work/1e3:11.3f} {P_kW:8.3f} {P_kW/target_power_kW:6.3f} {res.eta_tt:6.3f}")
            return stage, res, ko, Y_obl, Y_R, dY, A_exit, P_kW
    
        #  secant on power(mdot), seeded by the linear scale 
        out = run(mdot0, 1)
        m_prev, P_prev = mdot0, out[-1]
        m_cur = mdot0 * target_power_kW / P_prev           # power ~ linear in mdot
        converged = False
        for it in range(2, max_iter + 1):
            out = run(m_cur, it)
            P_cur = out[-1]
            f_cur = P_cur - target_power_kW
            if abs(f_cur) / target_power_kW < tol_power and abs(out[5]) < max(tol_Y * 10, 1e-5):
                converged = True
                break
            f_prev = P_prev - target_power_kW
            if f_cur == f_prev:
                break
            m_next = m_cur - f_cur * (m_cur - m_prev) / (f_cur - f_prev)
            m_prev, P_prev = m_cur, P_cur
            m_cur = max(m_next, 1e-6)
    
        stage, res, ko, Y_obl, Y_R, dY, A_exit, P_kW = out
        A_star = A_exit / AR
        A_star_choked = m_cur * np.sqrt(R * T01 / gamma) / P01 * ((gamma + 1) / 2) ** ((gamma + 1) / (2 * (gamma - 1)))
        result = dict(
            converged=converged, mdot=m_cur, A_throat=A_star, A_exit=A_exit, area_ratio=AR,
            d_throat_equiv=2 * np.sqrt(A_star / np.pi), d_exit_equiv=2 * np.sqrt(A_exit / np.pi),
            Me=Me, v_e=v_e, T_e=T_e, rho_e=rho_e, Y_R=Y_R, power_kW=P_kW,
            stage=stage, result=res, ko_loss=ko, history=history,
            mdot_cont_err=(res.mdot - m_cur) / m_cur,
        )
        if n_nozzles:
            result["A_throat_each"] = A_star / n_nozzles
            result["d_throat_each"] = 2 * np.sqrt(A_star / n_nozzles / np.pi)
    
        if verbose:
            print("\n" + ("CONVERGED" if converged else "NOT CONVERGED (last iterate shown)"))
            print(f"  mdot      = {m_cur*1e3:.3f} g/s")
            print(f"  A_throat  = {A_star*1e6:.3f} mm^2 (d_eq = {result['d_throat_equiv']*1e3:.3f} mm)"
                f"   [choked-flow check: {A_star_choked*1e6:.3f} mm^2]")
            print(f"  A_exit    = {A_exit*1e6:.3f} mm^2 (d_eq = {result['d_exit_equiv']*1e3:.3f} mm), A/A* = {AR:.4f}")
            if n_nozzles:
                print(f"  per nozzle (n={n_nozzles}): A* = {result['A_throat_each']*1e6:.3f} mm^2, d* = {result['d_throat_each']*1e3:.3f} mm")
            print(f"  Y_R = {Y_R:.4f}, power = {P_kW:.3f} kW ({P_kW/target_power_kW:.4f}x target), "
                f"stage-vs-input mdot mismatch = {result['mdot_cont_err']:.1e}")
        return result

    cg = size_cold_gas_stator(
        cg_stator, rotor, kacker_okapuu_data,
        P01=P0_Cold_Gas, T01=T0_Cold_Gas, P2=Pe_solution,
        gamma=gamma_N, R=R_N, rpm=RPM_GG_Start,
        alpha2_deg=stage.alpha2_deg,
        beta3_deg=rotor.design_state.beta3,
        t_max=rotor.sub_params['final_t_max'],
        A_t=stator.sub_params['effective_nozzle'].A_throat, # from the converged hot design (use_geometry=True run)
        target_power_kW=power_cold_gas,
        Y_R0=stage.Y_R, # start with loss pred from the hot-design solve
        n_nozzles=2,
        verbose=True
    )

    cg_stator.design_state = cg["result"].stator_state
    cg_stator.alpha_metal_2 = stage.alpha2_deg # note, I should open this as a param

    cg_stator.sub_params["stator_nozzle"] = tc.Nozzle(
        A_throat=cg["A_throat"] / cg_stator.num_blades,
        A_exit=cg["A_exit"] / cg_stator.num_blades,
        design_M2=cg_stator.design_state.M2,
        design_R=cg_stator.design_state.R_2,
        design_gamma=cg_stator.design_state.gamma_2
    )

    cg_stator.sub_params["effective_nozzle"] = tc.Nozzle(
        A_throat=cg["A_throat"],
        A_exit=cg["A_exit"],
        design_M2=cg_stator.design_state.M2,
        design_R=cg_stator.design_state.R_2,
        design_gamma=cg_stator.design_state.gamma_2
    )

    # cg stator geometry
    # b/c cg throat smaller the hub for it is at a larger radius
    cg_stator.r_2 = rotor.r_2
    cg_stator.r_hub_2 = rotor.r_hub_2
    cg_stator.r_hub_1 = cg_stator.r_hub_2
    cg_stator.r_1 = cg_stator.r_2
    cg_stator.h = cg_stator.r_2 - cg_stator.r_hub_2
    cg_stator.r_mean_1 = (cg_stator.r_1 + cg_stator.r_hub_1) / 2
    cg_stator.r_mean_2 = (cg_stator.r_2 + cg_stator.r_hub_2) / 2
    cg_stator.sub_params["alpha_stator_throat"] = params['S_throat_turning_fraction'] * cg_stator.design_state.alpha_2
    cg_stator.sub_params["throat_width"] = cg_stator.sub_params["stator_nozzle"].A_throat / cg_stator.h
    cg_stator.sub_params["throat_radius"] = cg_stator.sub_params["throat_width"] / 2
    cg_stator.sub_params["le_edge_thickness"] = params['S_cg_leading_edge_thickness']

    print(f"Stator Attributes: ")
    print(cg_stator)
    print(f"Stator Sub-Params: ")
    for k, v in cg_stator.sub_params.items():
        print(f"\t- {k}: {v}")

    cg_stator_res = moc_solver.design_nozzle(
        h_i = cg_stator.sub_params["throat_width"],
        M_i = 1.05,
        M_e = Me_solution,
        theta_i_deg = cg_stator.sub_params["alpha_stator_throat"],
        theta_e_deg = cg_stator.design_state.alpha_2,
        r_i = cg_stator.sub_params["throat_radius"],
        n_data = 200,
        gamma = cg_stator.design_state.gamma_2,
    )

    cg_stator.sub_params["exit_height"] = abs(cg_stator_res.upper_with_extension[-1, 1] - cg_stator_res.lower[-1, 1])
    cg_stator.sub_params["te_thickness"] = params['S_trailing_edge_thickness']
    # cg_stator.blade_spacing = 2 * np.pi * cg_stator.r_mean_2 * params['T_partial_admission'] / cg_stator.num_blades # [m]
    cg_stator.blade_spacing = cg_stator.sub_params["exit_height"] + cg_stator.sub_params["te_thickness"]  
    print(f"Stator blade spacing: {cg_stator.blade_spacing:.6f} m (exit height: {cg_stator.sub_params['exit_height']:.6f} m)")

    available_stator_exit_area = params['T_partial_admission'] * np.pi * (cg_stator.r_2**2 - cg_stator.r_hub_2**2) # [m^2]
    if available_stator_exit_area < cg_stator.sub_params["stator_nozzle"].A_exit:
        print(f"Warning: Available stator exit area ({available_stator_exit_area:.6f} m^2) is less than required exit area ({cg_stator.sub_params['stator_nozzle'].A_exit:.6f} m^2). Unable to fit stator blades in the available area.")
    else:
        print(f"Available stator exit area ({available_stator_exit_area:.6f} m^2) is sufficient for required exit area ({cg_stator.sub_params['stator_nozzle'].A_exit:.6f} m^2). Proceeding with stator design.")

    # cg_stator.sub_params["le_dist"] = params['S_cg_leading_edge_thickness'] * (max(cg_stator_res.upper_with_extension[:, 0]) - min(cg_stator_res.upper_with_extension[:, 0]))
    cg_stator.sub_params['bezier_tension'] = params['S_bezier_tension']

    # get the length of the hot gas stators (store in stator) in stator then find LE dist = length - 1/2 le_thickness such that the cold gas stators have same total len
    cg_nozzle_len = max(cg_stator_res.upper_with_extension[:, 0]) - min(cg_stator_res.upper_with_extension[:, 0])
    cg_stator.sub_params["le_dist"] = stator.c - cg_nozzle_len - 0.5 * params['S_cg_leading_edge_thickness']

    print(f"HG Stator Len: {stator.c}m, CG Stator Len: {cg_nozzle_len}m, CG LE Dist: {cg_stator.sub_params['le_dist']:.6f}m")

    img = moc_solver.plot_nozzle(cg_stator_res, True, "Stator Nozle Design", PLOT_AT_ONCE=PLOT_AT_ONCE, PLOT_WINDOW=pw, RETURN_IMAGE=True)
    img.save(f"{output_table_path}stator_nozzle_design.png")

    # plot of annulus 
    theta_arc = np.linspace(0, 2 * np.pi, 100)

    # offsets = [0, stator_blade_spacing/mean_radius, np.pi, np.pi + stator_blade_spacing/mean_radius]
    offsets = [np.pi/2 + i * cg_stator.blade_spacing/cg_stator.r_mean_2 for i in range(num_cg_nozzle)]
    # offsets = offsets + [np.pi + o for o in offsets] only on 1 side
    print("Generating stator exits at locations:")
    for i in range(len(offsets)):
        print(f"\t- Location {i}: {offsets[i]}")

    plt.figure()
    x_circ = cg_stator.r_mean_2 * np.cos(theta_arc)
    y_circ = cg_stator.r_mean_2 * np.sin(theta_arc)
    plt.plot(x_circ, y_circ, 'k--', label='Mean Radius')

    cg_stator_arc_thetas = np.linspace(0, cg_stator.sub_params["exit_height"] / cg_stator.r_mean_2, 100)
    for i, offset in enumerate(offsets):
        color = ['m', 'r', 'b', 'g'][i]
        radial_factor = (1.05 + i * 0) # in case want to adjust
        x_stator_arc = radial_factor * cg_stator.r_mean_2 * np.cos(cg_stator_arc_thetas + offset)
        y_stator_arc = radial_factor * cg_stator.r_mean_2 * np.sin(cg_stator_arc_thetas + offset)
        plt.plot(x_stator_arc, y_stator_arc, f'{color}--', markersize=5, label=f'Stator Exit Arc {i+1}')
    plt.axis('equal')
    plt.title('Stator Exit Arc at Mean Radius')
    plt.xlabel('X (m)')
    plt.ylabel('Y (m)')
    plt.legend()
    if PLOT_AT_ONCE:
        pw.addPlot("CG Stator Exit Arc", plt.gcf())
    else:
        plt.show()

    try:
        st = sbg.design_quadratic_stator(
            h_i=cg_stator.sub_params["throat_width"], 
            M_i=1.05, 
            M_e=cg_stator.sub_params['stator_nozzle'].design_M2, 
            theta_i_deg=cg_stator.sub_params['alpha_stator_throat'],
            theta_e_deg=cg_stator.design_state.alpha_2, 
            r_i=cg_stator.sub_params['throat_radius'],
            r_le=cg_stator.sub_params['le_edge_thickness'],
            s=cg_stator.blade_spacing, 
            le_dist=cg_stator.sub_params['le_dist'],
            half_angle=30,
            extend_for_te=True,
            N=num_nozzle, n_data=100, 
            gamma=cg_stator.design_state.gamma_2)
        sbg.print_stator_report(st)
        stator_fig, stator_ax = sbg.plot_cascade(st, show_net=False)
        x_upper, y_upper, x_lower, y_lower = sbg.get_stator_upper_lower(st)

        stator_data = {
            "x_upper": x_upper.tolist(),
            "y_upper": y_upper.tolist(),
            "x_lower": x_lower.tolist(),
            "y_lower": y_lower.tolist()
        }

        cg_stator.blade_geometries = [
            tc.BladeGeometry(
                x_lower=x_lower, y_lower=y_lower,
                x_upper=x_upper, y_upper=y_upper,
            )
        ]

        with open(f"{output_table_path}cg_stator_mesh_data.json", "w") as f:
            json.dump(stator_data, f)

        if PLOT_AT_ONCE:
            pw.addPlot("CG Stator Cascade Design", stator_fig)
        else:
            plt.show()
        stator_fig.savefig(f"{output_table_path}cg_stator_cascade_design.png", dpi=300)

        s_dist_fig, s_dist_ax, s_x, s_A = sbg.plot_area_dist(st)
        if PLOT_AT_ONCE:
            pw.addPlot("CG Stator Area Distribution", s_dist_fig)
        else:
            plt.show()
        s_dist_fig.savefig(f"{output_table_path}cg_stator_area_distribution.png", dpi=300)

        if GENERATE_COLD_GAS_STATOR_MESH:
            plan = tmesh_gen.plan_cascade(
                x_upper=stator_data["x_upper"], y_upper=stator_data["y_upper"],
                x_lower=stator_data["x_lower"], y_lower=stator_data["y_lower"],
                spacing=cg_stator.blade_spacing, n_blades_visible=2,
            )
            smesh_fig, smesh_ax = tmesh_gen.preview_domain(plan, save_path=os.path.join(output_table_path, "cg_stator_domain_preview.png"))

            if PLOT_AT_ONCE:
                pw.addPlot("CG Stator Domain Preview", smesh_fig)
            else:
                plt.show()

            tmesh_gen.build_cascade_mesh(
                x_upper=stator_data["x_upper"], y_upper=stator_data["y_upper"],
                x_lower=stator_data["x_lower"], y_lower=stator_data["y_lower"],
                spacing=cg_stator.blade_spacing,
                n_blades_visible=2,
                mesh_filename=f"cg_stator_domain_cascade.msh",
                output_folder=output_table_path,
            )


        if GENERATE_COLD_GAS_STATOR_CAD:
            offsets = [i * 
                        cg_stator.blade_spacing/cg_stator.r_mean_2 
                        for i in range(num_cg_nozzle + 1)] # i add 1 b/c the num nozzles is num exit passages so needs another blade to make passage
            # offsets = offsets + [np.pi + o for o in offsets]
            print("Generating stator exits at locations:")
            for i in range(len(offsets)):
                print(f"\t- Location {i}: {offsets[i]}")

            cg_stator.sub_params["r_disk"] = cg_stator.r_hub_2 - params['T_blade_disk_thickness'] / 1000.0  # Convert mm to m
            stator_cfg = tcad_gen.BladeDiskConfig(
                x_upper=np.array(stator_data["x_upper"]), y_upper=np.array(stator_data["y_upper"]),
                x_lower=np.array(stator_data["x_lower"]), y_lower=np.array(stator_data["y_lower"]),
                r_m=cg_stator.r_mean_2, r_hub=cg_stator.r_hub_2, r_tip=cg_stator.r_2, r_disk=cg_stator.sub_params["r_disk"],
                hub_width_factor=1.0005,
                num_blades=num_cg_nozzle,
                at_specified_points=True,
                specified_points=np.rad2deg(offsets),
                method="wrap",
                fuse_blades_to_hub=True,
                also_export_stl=True,
                output_path=f"{output_table_path}/cg_stator_cad.step",
            )
            cg_stator_workplane = tcad_gen.generate_bladed_disk(stator_cfg)

            if CADQUERY_SHOW:
                show(cg_stator_workplane, title="Cold Gas Stator CAD")

            if GENERATE_COLD_GAS_STATOR_FLOW_DOMAIN:
                passage_map = []
                for i in range(num_cg_nozzle):
                    passage_map.append(1)
                passage_map.append(0)  # last blade is not a passage, just a solid blade to close the loop
                cg_stator_fcfg = tcad_gen.FlowDomainConfig(blisk=stator_cfg, inlet_extension=0, outlet_extension=0.0, tip_extension=0.0)
                cg_stator_fcfg.output_path = f"{output_table_path}/cg_stator_flow_domain.step"
                cg_stator_fcfg.fuse_sectors = True
                cg_stator_fcfg.passage_map = passage_map
                tcad_gen.generate_flow_domain(cg_stator_fcfg)
    except Exception as e:
        print(f"Error occurred while designing cold gas stator: {e}")

    return [cg_stator, cg]


cg_stator, cg_dict = calc_cold_gas_stator()

"""
Off design performance
"""



def _A_Astar(M, g):
    return (1.0 / M) * ((2.0 / (g + 1.0)) * (1.0 + 0.5 * (g - 1.0) * M * M)) ** ((g + 1.0) / (2.0 * (g - 1.0)))
 
 
def _M_supersonic(A_ratio, g):
    if A_ratio <= 1.0 + 1e-12:
        return 1.0
    return brentq(lambda M: _A_Astar(M, g) - A_ratio, 1.0 + 1e-9, 60.0)
 
 
def choked_flow_factor(g, R, T0):
    """mdot = factor * A_throat * P01"""
    return np.sqrt(g / (R * T0)) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0)))
 
 
def P01_from_mdot(mdot, A_throat, g, R, T01):
    """Choked nozzle: use this to sweep mdot instead of P01 (hot gas)."""
    return mdot / (A_throat * choked_flow_factor(g, R, T01))
 
 
def _mu_of(mu, T):
    return float(mu(T)) if callable(mu) else float(mu)
 
 
def off_design_eval_stage(stator, rotor, gas, P01, T01, rpm, ko_data, alpha2_deg, *,
                          mu, branch="supersonic", Y0=1.0, relax=0.5, tol_Y=1e-6, max_iter=100,
                          approx_delta_beta_LE_upper=20.0, use_oblique_loss=True,
                          P3_lo_frac=0.02, n_scan=400):
    """
    i copy from before but just for off design so geom fixed and put the Yloss iter here
    """
    g, R = gas["gamma"], gas["R"]
    cp = gas.get("cp") or g * R / (g - 1.0)
    kap, ex = (g - 1.0) / g, g / (g - 1.0)
    omega = 2.0 * math.pi * rpm / 60.0
    st, ro = stator, rotor
 
    # stator (choked, ideal)
    A_e = st.sub_params["effective_nozzle"].A_exit
    A_t = st.sub_params["effective_nozzle"].A_throat
    M2 = _M_supersonic(A_e / A_t, g)
    T2 = T01 / (1.0 + 0.5 * (g - 1.0) * M2 ** 2)
    P2 = P01 * (T2 / T01) ** ex
    V2 = M2 * math.sqrt(g * R * T2)
    rho2 = P2 / (R * T2)
    mdot = choked_flow_factor(g, R, T01) * A_t * P01
    a2 = math.radians(alpha2_deg)
    Vx2, Vt2 = V2 * math.cos(a2), V2 * math.sin(a2)
 
    # rotor inlet (relative)
    r2 = ro.r_mean_2 if ro.r_mean_2 is not None else st.r_mean_2
    r3 = ro.r_mean_3 if ro.r_mean_3 is not None else r2
    U2, U3 = omega * r2, omega * r3
    Wt2 = Vt2 - U2
    W2 = math.hypot(Vx2, Wt2)
    beta2 = math.degrees(math.atan2(Wt2, Vx2))
    M2_rel = W2 / math.sqrt(g * R * T2)
    T02_rel = T2 + W2 ** 2 / (2.0 * cp)
    P02_rel = P2 * (T02_rel / T2) ** ex
 
    T03_rel = T02_rel + (U3 ** 2 - U2 ** 2) / (2.0 * cp) # rothalpy
    P03_rel_is_max = P2 * (T03_rel / T2) ** ex # independent of P3
    b3 = math.radians(ro.beta_metal_3) # signed, as stored (e.g. -48.06)
    beta3_deg = ro.beta_metal_3
 
    A2 = st.area_2 # fixed geometry
    A3 = ro.area_3
 
    # stator mass-flow consistency with rotor inlet area (sanity, not enforced)
    mdot_in_rotor = rho2 * Vx2 * A2
 
    def rotor_exit(P3, Y):
        T3_is = T2 * (P3 / P2) ** kap
        P03_rel_is = P3 * (T03_rel / T3_is) ** ex
        P03_rel = (P03_rel_is + Y * P3) / (1.0 + Y)
        T3 = T03_rel * (P3 / P03_rel) ** kap
        W3 = math.sqrt(max(2.0 * cp * (T03_rel - T3), 0.0))
        rho3 = P3 / (R * T3)
        Wx3 = W3 * math.cos(b3)
        return dict(T3_is=T3_is, P03_rel_is=P03_rel_is, P03_rel=P03_rel, T3=T3, W3=W3,
                    rho3=rho3, Wx3=Wx3, mdot3=rho3 * Wx3 * A3)
 
    P3_grid = np.geomspace(P3_lo_frac * P2, P03_rel_is_max * (1.0 - 1e-6), n_scan)
 
    def solve_P3(Y):
        f = np.array([rotor_exit(p, Y)["mdot3"] - mdot for p in P3_grid])
        idx = np.where(np.sign(f[:-1]) * np.sign(f[1:]) < 0)[0]
        if len(idx) == 0:
            return None
        k = idx[0] if branch == "supersonic" else idx[-1]
        return brentq(lambda p: rotor_exit(p, Y)["mdot3"] - mdot, P3_grid[k], P3_grid[k + 1], xtol=1e-6, rtol=1e-12)
 
    t_max = rotor.sub_params["final_t_max"]
    A_t_blade = rotor.sub_params["A_t"]
 
    # Y_R fixed point iter
    Y, status = Y0, "no_Y_convergence"
    P3 = ex_ = None
    for _ in range(max_iter):
        P3 = solve_P3(Y)
        if P3 is None:
            status = "no_continuity_root" # rotor cannot pass mdot/choked at this Y
            break
        e = rotor_exit(P3, Y)
        M3_rel = e["W3"] / math.sqrt(g * R * e["T3"])
        Re = rho2 * W2 * ro.c / _mu_of(mu, T2)
        ko = sa.nasa_kacker_okapuu_loss(
            ko_data=ko_data, Re=Re, M_in=M2_rel, M_out=M3_rel,
            alpha_in_deg=beta2, alpha_out_deg=beta3_deg,
            beta_in_deg=beta2, beta_out_deg=beta3_deg,
            t_max=t_max, A_t=A_t_blade, chord=ro.c, axial_chord=ro.c, pitch=ro.pitch,
            k=ro.sub_params["tip_clearance"], te_thickness=ro.sub_params["te_thickness"],
            height=ro.h, P_in=P2, P_out=P3, gamma=g, rH_rT=ro.r_hub_2 / ro.r_2,
            shrouded=False, use_CFM=False, row="rotor", debug=False)
        Y_obl = 0.0
        if use_oblique_loss:
            Y_obl = sa.Y_oblique(ro.beta_metal_2, approx_delta_beta_LE_upper + beta2, beta2,
                                 P02_rel, P2, M2_rel, g, no_warn=True)
        Y_new = ko.Y + Y_obl
        if abs(Y_new - Y) < tol_Y:
            Y, status = Y_new, "ok"
            break
        Y = (1.0 - relax) * Y + relax * Y_new
 
    if status != "ok":
        return dict(status=status, converged=False, Y_R=Y, P2=P2, M2=M2, mdot=mdot,
                    P01=P01, T01=T01, rpm=rpm, power_kW=np.nan, result=None, stage=None)
 
    e = rotor_exit(P3, Y)
    T3, W3, rho3, Wx3 = e["T3"], e["W3"], e["rho3"], e["Wx3"]
    P03_rel = e["P03_rel"]
    Wt3 = W3 * math.sin(b3)
    Vt3 = Wt3 + U3
    V3 = math.hypot(Wx3, Vt3)
    alpha3 = math.degrees(math.atan2(Vt3, Wx3))
    T03 = T3 + V3 ** 2 / (2.0 * cp)
    P03 = P3 * (T03 / T3) ** ex
    M3 = V3 / math.sqrt(g * R * T3)
    M3_rel = W3 / math.sqrt(g * R * T3)
    mdot3 = rho3 * Wx3 * A3
 
    work = cp * (T01 - T03)
    work_euler = U2 * Vt2 - U3 * Vt3
    power = mdot * work
    torque = power / omega if omega else float("nan")
 
    zeta_R = (T3 - e["T3_is"]) / (0.5 * W3 ** 2 / cp)
    loss = 0.5 * W3 ** 2 * zeta_R
    eta_tt = 1.0 / (1.0 + loss / work) if work > 0 else float("nan")
    T03_ss = T01 * (P03 / P01) ** kap
    eta_tt_direct = (T01 - T03) / (T01 - T03_ss)
    T3_ss = T01 * (P3 / P01) ** kap
    eta_ts = (T01 - T03) / (T01 - T3_ss)
    Yp_R = (P02_rel - P03_rel) / (0.5 * rho3 * W3 ** 2)
 
    stage = tc.Stage(stator=st, rotor=ro, T01=T01, P01=P01, gamma=g, R=R, rpm=rpm,
                  alpha2_deg=alpha2_deg, beta3_deg=beta3_deg, Y_N=0.0, Y_R=Y,
                  P2=P2, P3=P3, cp=cp)
 
    # stator state for this operating point (don't touch st.design_state)
    ss = dataclasses.replace(
        st.design_state,
        gamma_1=g, R_1=R, c_p_1=cp, gamma_2=g, R_2=R, c_p_2=cp,
        V2=V2, V2_is=V2, M2=M2, P1=P01, P01=P01, T1=T01, T01=T01,
        P2=P2, P02=P01, P02_is=P01, T2=T2, T2_is=T2, T02=T01, T02_is=T01,
        mdot_1=mdot, mdot_2=mdot)
 
    rstate = tc.Rotor_Thermodynamic_State(
        gamma_2=g, R_2=R, c_p_2=cp, gamma_3=g, R_3=R, c_p_3=cp,
        P2=P2, P02=P01, T2=T2, T02=T01, v2=V2,
        T02_rel_is=T02_rel, P02_rel_is=P02_rel, P02_rel=P02_rel, T02_rel=T02_rel, w2=W2, u2=U2,
        M2=M2, M2_rel=M2_rel, alpha2=alpha2_deg, beta2=beta2,
        T03_rel=T03_rel, T03_rel_is=T03_rel, T3=T3, T3_is=e["T3_is"], T03=T03,
        P03=P03, P03_rel=P03_rel, P03_rel_is=e["P03_rel_is"], P3=P3, P3_is=P3,
        v3=V3, u3=U3, w3=W3, w3_is=math.sqrt(2 * cp * (T03_rel - e["T3_is"])),
        alpha3=alpha3, beta3=beta3_deg, M3=M3, M3_rel=M3_rel,
        mdot_2=mdot, mdot_3=mdot3, mdot_diff=mdot - mdot3,
        efficiency=eta_tt, y_loss=Y,
        power_ideal=power / eta_tt if eta_tt and eta_tt == eta_tt else float("nan"),
        power_actual=power, rpm=rpm)
 
    res = tc.StageResult(
        stator_state=ss, rotor_state=rstate,
        zeta_N=0.0, zeta_R=zeta_R, Yp_N=0.0, Yp_R=Yp_R,
        eta_tt=eta_tt, eta_tt_direct=eta_tt_direct, eta_ts=eta_ts,
        work=work, work_euler=work_euler, power=power, torque=torque,
        T03=T03, P03=P03, P3ss=P3, T3ss=T3_ss,
        mdot=mdot, mdot_diff=mdot - mdot3, converged=True,
        extras=dict(U2=U2, U3=U3, Vx2=Vx2, Vx3=Wx3, Vt2=Vt2, Vt3=Vt3, omega=omega,
                    rho2=rho2, rho3=rho3, A2=A2, A3=A3, cp=cp, gamma=g, R=R,
                    mdot_in_rotor=mdot_in_rotor, P3_over_P2=P3 / P2))
 
    nd = sa.nondimensional_params(stage, res, mu=_mu_of(mu, T01))
    return dict(status="ok", converged=True, stage=stage, result=res, ko_loss=ko, Y_R=Y,
                nd=nd, P01=P01, T01=T01, rpm=rpm, P2=P2, P3=P3, M2=M2,
                mdot=mdot, power_kW=power / 1e3, eta_tt=eta_tt, eta_ts=eta_ts, torque=torque)
 
 
def performance_map(stator, rotor, gas, P01_arr, rpm_arr, T01, ko_data, alpha2_deg, *, mu,
                    nd_keys=("flow_param", "PR_tt", "PR_ts", "mech_mach", "Re", "mdot_corrected",
                             "N_corrected_rpm", "stage_loading", "flow_factor_2", "flow_factor_3"),
                    **kw):
    """
    P01_arr: 1D array of inlet total pressures
    T01: inlet total temperature 
    Returns dict of 2D arrays indexed [i_P01, j_rpm]
    """
    P01_arr, rpm_arr = np.asarray(P01_arr, float), np.asarray(rpm_arr, float)
    T01_arr = np.broadcast_to(np.asarray(T01, float), P01_arr.shape)
    shp = (len(P01_arr), len(rpm_arr))
    keys = ["power_kW", "mdot", "eta_tt", "eta_ts", "torque", "P3", "P2", "Y_R", "converged"]
    out = {k: np.full(shp, np.nan) for k in keys}
    out.update({k: np.full(shp, np.nan) for k in nd_keys})
    status = np.empty(shp, dtype=object)

    failed = []
 
    # for i, (P01, T01i) in enumerate(zip(P01_arr, T01_arr)):
    #     Y_prev = 1.0
    #     for j, rpm in enumerate(rpm_arr):
    #         try:
    #             o = off_design_eval_stage(stator, rotor, gas, P01, T01i, rpm, ko_data, alpha2_deg,
    #                                       mu=mu, Y0=Y_prev, **kw)
    #         except Exception as ex_:
    #             status[i, j] = f"error: {type(ex_).__name__}"
    #             failed.append((i, j, str(ex_)))
    #             continue
    #         status[i, j] = o["status"]
    #         if o["status"] != "ok":
    #             continue
    #         Y_prev = o["Y_R"]
    #         for k in keys:
    #             out[k][i, j] = float(o[k])
    #         for k in nd_keys:
    #             out[k][i, j] = o["nd"][k]

    for i, (P01, T01i) in enumerate(tqdm(
        zip(P01_arr, T01_arr),
        total=min(len(P01_arr), len(T01_arr)),
        desc="Inlet conditions",
        unit="condition"
    )):
        Y_prev = 1.0

        for j, rpm in enumerate(tqdm(
            rpm_arr,
            desc=f"  Condition {i + 1}",
            unit="rpm",
            leave=False
        )):
            try:
                o = off_design_eval_stage(
                    stator, rotor, gas, P01, T01i, rpm, ko_data, alpha2_deg,
                    mu=mu, Y0=Y_prev, **kw
                )
            except Exception as ex_:
                status[i, j] = f"error: {type(ex_).__name__}"
                failed.append((i, j, str(ex_)))
                continue

            status[i, j] = o["status"]

            if o["status"] != "ok":
                continue

            Y_prev = o["Y_R"]

            for k in keys:
                out[k][i, j] = float(o[k])

            for k in nd_keys:
                out[k][i, j] = o["nd"][k]
            
    out["status"] = status
    out["P01"], out["rpm"] = P01_arr, rpm_arr

    print("Failed evaluations:", "\n".join(f"i={i}, j={j}, error={err}" for i, j, err in failed))

    return out

def _mu_sutherland_N2(T):
    # N2: mu_ref = 1.781e-5 Pa s @ 300.55 K, S = 111 K
    return 1.781e-5 * (T / 300.55) ** 1.5 * (300.55 + 111.0) / (T + 111.0)

def compute_off_design_performance():
    num_mdot = 15
    num_rpm = 15

    hg_ds = stator.design_state

    # hot gas
    turbine_rpm = params['T_design_rpm'] # [RPM]
    # m_dot_range = np.linspace(0.1 * m_dot, 1.5 * m_dot, num_mdot) # but you could vary Pressure instead and then get m_dot from compressible (or vice versa) 
    rpm_range = np.linspace(0,  1.5 * turbine_rpm, num_rpm)

    gas_hot = dict(gamma=hg_ds.gamma_2, R=hg_ds.R_2, cp=hg_ds.c_p_2)
    A_t = stator.sub_params["effective_nozzle"].A_throat
    # P01_arr = [P01_from_mdot(m, A_t, gas_hot["gamma"], gas_hot["R"], hg_ds.T01) for m in m_dot_range]
    P01_arr = np.linspace(0.1 * stator.design_state.P01, 1.5 * stator.design_state.P01, num_mdot)
    m_dot_range = isentropic.calc_mdot(
        P0=P01_arr,
        T0=hg_ds.T01,
        gamma=gas_hot["gamma"],
        R=gas_hot["R"],
        A=A_t,
        M=1.0,
    )
    

    print("P01_arr sample:", P01_arr[:5])
    print("rpm_range sample:", rpm_range[:5])

    mapH = performance_map(stator, rotor, gas_hot, P01_arr, rpm_range, hg_ds.T01, kacker_okapuu_data,
                           alpha2_deg=stator.alpha_metal_2, mu=stator.sub_params["viscosity"])

    fig = plt.figure()
    # plt.contourf(rpm_range, mapH['P01'], mapH['power_kW'], mask=mapH['status'] != 'ok')  # mask NaN where status != 'ok'
    # mapped_power = np.ma.masked_where(mapH['status'] != 'ok', mapH['power_kW'])
    mapped_power = mapH['power_kW']
    plt.contourf(rpm_range, m_dot_range, mapped_power)  # mask NaN where status != 'ok'
    plt.xlabel("RPM")
    plt.ylabel("Mass Flow Rate (kg/s)")
    plt.title("Hot Gas Performance Map")
    plt.colorbar()

    if PLOT_AT_ONCE:
        pw.addPlot("Hot Gas Performance Map", plt.gcf())
    else:
        plt.show()

    H_map_vals = {"m_dot_range": m_dot_range, "P01": P01_arr, "rpm_range": rpm_range, "mapH": mapH}


    # cold gas
    cg_ds = cg_stator.design_state

    gamma_N = params['gamma_N2']
    R_N = params['R_N2'] # J/(kg*K)
    rho_N = params['rho_N2'] # kg/m^3

    Upstream_Temperature = params['T0_Cold_Gas'] # K

    n2_standard_temp = params['N2_standard_temp']; # K
    n2_standard_pressure = params['N2_standard_pressure']; # Pa

    # tescom_coeff_file = "./component_data/tescom26_1100_polyfit_coefficients.json"
    # try:
    #     with open(tescom_coeff_file, 'r') as f:
    #         tescom_data = json.load(f)
    #         tescom_coeffs = tescom_data['Coefficients']
    #         tescom_pressure_range_psi = tescom_data['Static Pressure Range (Gauge)']
    #         tescom_flow_rate_range_scfm = tescom_data['Flow Rate Range (SCFM)']
    #         tescom_outlet_area_in2 = tescom_data['Outlet Area (in^2)']
    #         tescom_raw_data = tescom_data['Raw Data Points']
    # except Exception as e:
    #     print(f"Error loading Tescom data: {e}\n Go to component_data and run the processing script")
    #     return

    # # calculate Mach number at throat and exit for cold gas
    # A_tescom = tescom_outlet_area_in2 * params['in_to_m']**2
    # flow_rate_scfm = np.linspace(tescom_flow_rate_range_scfm[0], tescom_flow_rate_range_scfm[1], num_mdot)
    # tescom_pressures_psig = np.polyval(tescom_coeffs, flow_rate_scfm)
    # tescom_pressures_pa = tescom_pressures_psig * params['psi_to_pa'] + params['P_atm_pa']
    # flow_rate_acfm = flow_rate_scfm / (tescom_pressures_pa / n2_standard_pressure) / (n2_standard_temp / Upstream_Temperature)
    # flow_rate_m3_s = flow_rate_acfm * params['cfm_to_m3ps']

    # # assuming upstream temperature, calculate density
    # density_N2 = tescom_pressures_pa / (R_N * Upstream_Temperature) # ideal gas law

    # mass_flow_rate = flow_rate_m3_s * density_N2 # kg/s
    # mass_flow_rate_lbm_s = mass_flow_rate / params['lbm_to_kg'] # lbm/s
    # velocity_tescom = mass_flow_rate / (density_N2 * A_tescom)
    # # T_tescom = [tescom_pressures_pa[i] / (rho_N * R_N) for i in range(num_mdot)] # ideal gas law
    # T_tescom = [Upstream_Temperature for i in range(num_mdot)] # assume constant temperature
    # M_tescom = [velocity_tescom[i] / np.sqrt(gamma_N * R_N * T_tescom[i]) for i in range(num_mdot)]
    # rho_0 = [density_N2[i] * isentropic.calc_rho0_rho_ratio(M_tescom[i], gamma_N) for i in range(num_mdot)]
    # # T0 = [Upstream_Temperature * isentropic.calc_T0_T_ratio(M_tescom[i], gamma_N) for i in range(num_mdot)]
    # T0 = [tescom_pressures_pa[i] / (rho_0[i] * R_N) for i in range(num_mdot)] 
    # P_0 = [tescom_pressures_pa[i] * isentropic.calc_P0_P_ratio(M_tescom[i], gamma_N) for i in range(num_mdot)]

    # M_throat = [isentropic.calc_M_from_A_ratio(A_tescom / cg_stator.sub_params['effective_nozzle'].A_throat, gamma_N, M1=M_tescom[i]) for i in range(num_mdot)]
    # # at stator exit
    # M_exit = [isentropic.calc_M_from_A_ratio(cg_stator.sub_params['effective_nozzle'].A_throat / cg_stator.sub_params['effective_nozzle'].A_exit, gamma_N, M1=M_throat[i]) for i in range(num_mdot)]
    # rho_exit = [rho_0[i] * isentropic.calc_rho_rho0_ratio(M_exit[i], gamma_N) for i in range(num_mdot)]
    # T_e = [T0[i] * isentropic.calc_T_T0_ratio(M_exit[i], gamma_N) for i in range(num_mdot)]    
    # P_e = [P_0[i] * isentropic.calc_P_P0_ratio(M_exit[i], gamma_N) for i in range(num_mdot)]
    # V_exit = [M_exit[i] * np.sqrt(gamma_N * R_N * T_e[i]) for i in range(num_mdot)]

    T_Tank_Cold_Gas = params['T0_Cold_Gas'] # K
    P0_range_psi = np.linspace(200, params['P0_Cold_Gas'], num_mdot)
    P0_range = P0_range_psi * params['psi_to_pa']
    T0_Cold_Gas = np.array([af.RegulatorOutletTemperature(
        gas='Nitrogen',
        P_in=params['P_Tank_Cold_Gas'],
        T_in=T_Tank_Cold_Gas,
        P_out=P0_range_psi[i]
    ) for i in range(num_mdot)])
    m_dot_range = isentropic.calc_mdot(
        P0=P0_range,
        T0=T0_Cold_Gas,
        gamma=params['gamma_N2'],
        R=params['R_N2'],
        A=cg_stator.sub_params['effective_nozzle'].A_throat,
        M=1.0,  # assume sonic condition at the throat
    )
    
    gamma_N = params['gamma_N2']
    R_N = params['R_N2'] # J/kg-K

    turbine_rpm = params['T_design_rpm'] # [RPM]
    rpm_range = np.linspace(0,  1.5 * turbine_rpm, num_rpm)

    gas_cold = dict(gamma=params['gamma_N2'], R=params['R_N2'])
    mapC = performance_map(cg_stator, rotor, gas_cold, P0_range, rpm_range, T0_Cold_Gas, kacker_okapuu_data,
                         alpha2_deg=cg_stator.alpha_metal_2, mu=_mu_sutherland_N2)
    fig = plt.figure()
    # plt.contourf(rpm_range, mapC['P01'], mapC['power_kW'], mask=mapC['status'] != 'ok')  # mask NaN where status != 'ok'
    c_mapped_power = mapC['power_kW']
    # c_mapped_power = np.ma.masked_where(mapC['status'] != 'ok', mapC['power_kW'])
    plt.contourf(rpm_range, m_dot_range, c_mapped_power)  # mask NaN where status != 'ok'
    plt.xlabel("RPM")
    plt.ylabel("Mass Flow Rate")
    plt.title("Cold Gas Performance Map (kg/s)")
    plt.colorbar()
    
    if PLOT_AT_ONCE:
        pw.addPlot("Cold Gas Performance Map", plt.gcf())
    else:
        plt.show()

    C_map_vals = {"m_dot_range": m_dot_range, "P01": P0_range, "rpm_range": rpm_range, "mapC": mapC}

    return [H_map_vals, C_map_vals]

H_map_vals, C_map_vals = compute_off_design_performance()

# print a few sample values from the performance maps
# print("H_map_vals sample:", H_map_vals['m_dot_range'][:5], H_map_vals['P01'][:5], H_map_vals['rpm_range'][:5])
# print("C_map_vals sample:", C_map_vals['m_dot_range'][:5], C_map_vals['P01'][:5], C_map_vals['rpm_range'][:5])

# # write performance map data to file (np ndarray)
np.save(output_table_path + "H_map_vals.npy", H_map_vals)
np.save(output_table_path + "C_map_vals.npy", C_map_vals)


# cfd cylindrical outlet domain

def make_cylinder(r, h):
    """Create a cylinder of radius r and height h, centered on the XY plane."""
    return cq.Workplane("XY").circle(r).extrude(h)

# try:    
#     cylinder = make_cylinder(stator.r_2 * 1000, params['T_FlowDomain_Outlet_Length'] * 1000)
#     # cylinder = cylinder.scale(1000.0) # scale to m
#     cq.exporters.export(cylinder, f"{output_table_path}rotor_cfd_exit_flow_domain.step")
#     print(f"CFD exit flow domain exported to {output_table_path}rotor_cfd_exit_flow_domain.step")
# except Exception as e:
#     print(f"Error occurred while creating CFD exit flow domain: {e}")


# plot at once

if PLOT_AT_ONCE:
    # plt.show()
    pw.show()