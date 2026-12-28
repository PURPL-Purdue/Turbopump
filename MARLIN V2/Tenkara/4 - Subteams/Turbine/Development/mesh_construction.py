import json
import os
import numpy as np

from turbine_design import mesh_generation as tmesh_gen

if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    output_folder = os.path.join(here, "output_tables")
    os.makedirs(output_folder, exist_ok=True)
    data_path = os.path.join(output_folder, "stator_mesh_data.json")

    with open(data_path) as f:
        data = json.load(f)

    spacing = 5.7 * 0.001778  # blade pitch

    plan = tmesh_gen.plan_cascade(
        x_upper=data["x_upper"], y_upper=data["y_upper"],
        x_lower=data["x_lower"], y_lower=data["y_lower"],
        spacing=spacing, n_blades_visible=2,
    )
    tmesh_gen.preview_domain(plan, save_path=os.path.join(output_folder, "domain_preview.png"))

    tmesh_gen.build_cascade_mesh(
        x_upper=data["x_upper"], y_upper=data["y_upper"],
        x_lower=data["x_lower"], y_lower=data["y_lower"],
        spacing=spacing,
        n_blades_visible=2,
        mesh_filename="stator_cascade.msh",
        output_folder=output_folder,
    )