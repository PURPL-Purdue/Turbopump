from turbine_design import stator_blade_gen as sbg
import matplotlib.pyplot as plt
import numpy as np

if __name__ == "__main__":
    h_i = 1.0
    M_i = 1.05
    theta_i_deg = 40.0
    M_e = 2.5
    theta_e_deg = 60.0
    r_i = 1.5
    r_le = 1.0
    s = 5.7
    N = 20
    n_data = 40

    st = sbg.design_stator(h_i=h_i, M_i=M_i, theta_i_deg=theta_i_deg,
                       M_e=M_e, theta_e_deg=theta_e_deg, r_i=r_i,
                       r_le=r_le, s=s, N=N, n_data=n_data)
    sbg.print_stator_report(st)
    sbg.plot_cascade(st, show_net=False)
    plt.show()

    output_table_path = "output_tables/"

    GENERATE_MESH = False

    if GENERATE_MESH:
        import turbine_design.mesh_generation as tmesh_gen

        # take upper half of LE arc and suction surface to get x_upper, y_upper
        # take lower half of LE arc and pressure surface to get x_lower, y_lower
        le_arc = st.le_arc

        le_arc_x_min = le_arc[:, 0].min()
        le_arc_x_min_idx = np.argmin(le_arc[:, 0])

        x_lower = np.flipud(le_arc[:le_arc_x_min_idx, 0])
        y_lower = np.flipud(le_arc[:le_arc_x_min_idx, 1])
        x_upper = le_arc[le_arc_x_min_idx:, 0]
        y_upper = le_arc[le_arc_x_min_idx:, 1]

        x_lower = np.concatenate([x_lower, st.pressure[:, 0]])
        y_lower = np.concatenate([y_lower, st.pressure[:, 1]])
        x_upper = np.concatenate([x_upper, st.suction[:, 0]])
        y_upper = np.concatenate([y_upper, st.suction[:, 1]])

        x_upper_end = st.suction[-1, 0]
        y_upper_end = st.suction[-1, 1]
        x_lower_end = st.pressure[-1, 0]
        y_lower_end = st.pressure[-1, 1]

        n_inter_points = 10
        x_te = np.linspace(x_lower_end, x_upper_end, n_inter_points)
        y_te = np.linspace(y_lower_end, y_upper_end, n_inter_points)

        x_lower = np.concatenate([x_lower, x_te])
        y_lower = np.concatenate([y_lower, y_te])

        # x_lower = np.concatenate([x_lower, [st.suction[-1, 0]]])
        # y_lower = np.concatenate([y_lower, [st.suction[-1, 1]]])

        # mesh_params = tmesh_gen.CascadeMeshParams()
        # mesh_params.N_blades_mesh = 5
        # mesh_params.inlet_chord_fraction = 1.0
        # mesh_params.outlet_chord_fraction = 2.0
        # mesh_params.n_inflation_layers = 20
        # mesh_params.first_layer_height = 2e-6
        # mesh_params.inflation_growth_rate = 1.2
        # mesh_params.le_te_refinement_factor = 4.0
        # mesh_params.le_te_refinement_radius = 0.08
        # mesh_params.mesh_size_farfield = None
        # mesh_params.mesh_size_blade = None
        # mesh_params.inlet_velocity_mag = 0
        # mesh_params.outlet_static_pressure = 303000

        # print(mesh_params.summary())

        scale_factor = 0.001778 # m per unit

        x_lower_scaled = x_lower * scale_factor
        y_lower_scaled = y_lower * scale_factor
        x_upper_scaled = x_upper * scale_factor
        y_upper_scaled = y_upper * scale_factor

        # sanity check plot
        plt.figure(figsize=(12, 9))
        plt.plot(x_lower_scaled, y_lower_scaled, "r-", lw=2, label="lower wall")
        plt.plot(x_upper_scaled, y_upper_scaled, "b-", lw=2, label="upper wall")
        plt.axis("equal")
        plt.xlabel("x (m)")
        plt.ylabel("y (m)")
        plt.title("Scaled stator blade walls for mesh generation")
        plt.grid(alpha=0.25)
        plt.legend()
        plt.show()

        # write x_lower, y_lower, x_upper, y_upper to json file for debugging
        import json
        mesh_data = {
            "x_lower": x_lower_scaled.tolist(),
            "y_lower": y_lower_scaled.tolist(),
            "x_upper": x_upper_scaled.tolist(),
            "y_upper": y_upper_scaled.tolist(),
        }
        with open(f"{output_table_path}stator_mesh_data.json", "w") as f:
            json.dump(mesh_data, f)

        # try:
        #     mesher = tmesh_gen.CascadeMesher(
        #         x_lower_scaled, y_lower_scaled, x_upper_scaled, y_upper_scaled,
        #         alpha1=0, alpha2=theta_e_deg, beta=theta_e_deg,
        #         N_blades_total=N, R_mean=(N * s / (2 * math.pi)) * scale_factor,
        #         params=mesh_params,
        #     )
        #     mesher.build(output_dir=f"{output_table_path}stator_case", case_name="stator")
        # except Exception as e:
        #     print(f"Error occurred while generating mesh: {e}")