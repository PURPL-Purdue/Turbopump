import turbine_design.cad_gen as cad_gen
import numpy as np
import matplotlib.pyplot as plt

if __name__ == "__main__":
    import json

    output_folder = "output_tables"
    with open(f"{output_folder}/rotor_mesh_data.json", "r") as f:
        d = json.load(f)

    # Use the rotor_mesh_data to create the CAD model
    x_upper = np.array(d["x_upper"])
    y_upper = np.array(d["y_upper"])
    x_lower = np.array(d["x_lower"])
    y_lower = np.array(d["y_lower"])
 
    plt.figure()
    plt.plot(x_lower, y_lower, label="Lower Surface")
    plt.plot(x_upper, y_upper, label="Upper Surface")
    plt.axis("equal")
    plt.title("Scaled Blade Geometry for CAD Generation")
    plt.legend()
    plt.show()  

    method = "constant"

    rotor_cfg = cad_gen.BladeDiskConfig(
        x_upper=np.array(d["x_upper"]), y_upper=np.array(d["y_upper"]),
        x_lower=np.array(d["x_lower"]), y_lower=np.array(d["y_lower"]),
        r_m=0.0483, r_hub=0.0458, r_tip=0.0508, r_disk=0.0448,
        num_blades=40,
        method=method,
        fuse_blades_to_hub=True,
        also_export_stl=True,
        output_path=f"{output_folder}/rotor_{method}_assembly.step",
    )
    cad_gen.generate_bladed_disk(rotor_cfg)

    rotor_fcfg = cad_gen.FlowDomainConfig(blisk=rotor_cfg, inlet_extension=0, outlet_extension=0.0, tip_extension=0.000762)
    rotor_fcfg.output_path = f"{output_folder}/rotor_flow_domain.step"
    rotor_fcfg.fuse_sectors = True
    cad_gen.generate_flow_domain(rotor_fcfg)

    rotor_fcfg.periodic_blades = 4
    rotor_fcfg.output_path = f"{output_folder}/rotor_flow_domain_periodic.step"
    cad_gen.generate_flow_domain(rotor_fcfg)

    with open(f"{output_folder}/stator_mesh_data.json", "r") as f:
        d_stator = json.load(f)

    method = "wrap"

    stator_cfg = cad_gen.BladeDiskConfig(  
        x_upper=np.array(d_stator["x_upper"]), y_upper=np.array(d_stator["y_upper"]),
        x_lower=np.array(d_stator["x_lower"]), y_lower=np.array(d_stator["y_lower"]),
        r_m=0.0483, r_hub=0.0458, r_tip=0.0508, r_disk=0.0448,
        hub_width_factor=1.0005,
        num_blades=10,
        method=method,
        fuse_blades_to_hub=True,
        also_export_stl=True,
        output_path=f"{output_folder}/stator_{method}_assembly.step",
    )
    cad_gen.generate_bladed_disk(stator_cfg)

    # generate flow domain
    stator_fcfg = cad_gen.FlowDomainConfig(blisk=stator_cfg, inlet_extension=0.01, outlet_extension=0.001, tip_extension=0)
    stator_fcfg.output_path = f"{output_folder}/stator_flow_domain.step"
    stator_fcfg.fuse_sectors = True
    cad_gen.generate_flow_domain(stator_fcfg)
