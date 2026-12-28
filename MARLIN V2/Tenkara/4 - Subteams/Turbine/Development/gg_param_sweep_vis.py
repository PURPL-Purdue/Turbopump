import re
import csv
import tkinter as tk
from pathlib import Path
from PIL import Image, ImageTk
import yaml

from turbine_design.cea_helpers import get_chamber_properties


ROOT = Path("./output_tables/gg_param_sweep_results")

PARAM_RE = re.compile(
    r"mdot_([\d.]+)_OF_([\d.]+)_Pc_([\d.]+)"
)

EFF_RE = re.compile(r"pred_eff_([\d.]+)")

IMAGE_NAMES = [
    "blade_distances.png",
    "blade_geometry.png",
    "velocity_triangles.png",
]

yaml_path = "../../v2params.yaml"

with open(yaml_path, 'r') as file:
    params = yaml.safe_load(file)

fuel = params['GG_fuel']
oxidizer = params['GG_oxidizer']

fuel_temp = params['GG_fuel_inlet_temp'] * params['R_to_K']
ox_temp = params['GG_oxidizer_inlet_temp'] * params['R_to_K']
P_nozzle_exit = params['S_design_exit_pressure'] * params["psi_to_bar"]  # psi -> bar

cases = {}

for case_dir in ROOT.iterdir():

    if not case_dir.is_dir():
        continue

    match = PARAM_RE.fullmatch(case_dir.name)

    if not match:
        continue

    mdot, of, pc = map(float, match.groups())

    for eff_dir in case_dir.iterdir():

        if not eff_dir.is_dir():
            continue

        match_eff = EFF_RE.fullmatch(eff_dir.name)

        if not match_eff:
            continue

        eff = float(match_eff.group(1))

        cases[(mdot, pc, of, eff)] = eff_dir


mdots = sorted({k[0] for k in cases})
pcs   = sorted({k[1] for k in cases})
ofs   = sorted({k[2] for k in cases})
effs  = sorted({k[3] for k in cases})


root = tk.Tk()
root.title("Gas Generator Parameter Sweep")
root.geometry("1400x850")

controls = tk.Frame(root)
controls.pack(fill="x", padx=10, pady=10)

image_frame = tk.Frame(root)
image_frame.pack(fill="both", expand=True)

info_label = tk.Label(
    root,
    text="",
    font=("Arial", 14),
    justify="left"
)
info_label.pack(pady=10)


image_labels = []

for _ in range(3):

    label = tk.Label(
        image_frame,
        text="No data",
        width=45,
        height=25,
        relief="sunken"
    )

    label.pack(side="left", expand=True, fill="both", padx=5)
    image_labels.append(label)


sliders = {}


def make_slider(name, values):

    frame = tk.Frame(controls)
    frame.pack(side="left", expand=True, fill="x", padx=5)

    label = tk.Label(frame, text=name)
    label.pack()

    value_label = tk.Label(frame, text="")
    value_label.pack()

    slider = tk.Scale(
        frame,
        from_=0,
        to=len(values) - 1,
        orient="horizontal",
        showvalue=False,
        command=lambda _, n=name: update_display()
    )

    slider.pack(fill="x")

    sliders[name] = (slider, values, value_label)


make_slider("mdot", mdots)
make_slider("Pc",   pcs)
make_slider("OF",   ofs)
make_slider("eff",  effs)

def read_horsepower(csv_path):

    if not csv_path.exists():
        return None

    with open(csv_path, newline="") as f:

        for row in csv.DictReader(f):

            if row["Parameter"] == "Expected Horsepower (HP)":
                return float(row["Value"])

    return None


def update_display():

    values = {}

    for name, (slider, options, label) in sliders.items():

        value = options[slider.get()]
        values[name] = value

        label.config(text=f"{value:.6g}")

    key = (
        values["mdot"],
        values["Pc"],
        values["OF"],
        values["eff"]
    )

    folder = cases.get(key)

    # Blank display if this exact combination does not exist
    if folder is None:

        for label in image_labels:
            label.config(image="", text="No data")
            label.image = None

        info_label.config(text="No data for this parameter combination")
        return

    # Display images
    window_width = root.winfo_width()
    image_width = window_width // 3 - 15

    for label, image_name in zip(image_labels, IMAGE_NAMES):

        path = folder / image_name

        if not path.exists():

            label.config(image="", text="No data")
            label.image = None
            continue

        image = Image.open(path)
        # image.thumbnail((450, 650))
        image.resize((image_width, int(image_width * image.height / image.width)))

        photo = ImageTk.PhotoImage(image)

        label.config(image=photo, text="")
        label.image = photo

    # Read expected horsepower
    hp = read_horsepower(folder / "turbine_parameters.csv")

    try:
        cea_results = get_chamber_properties(
            fuel,
            oxidizer,
            values["OF"],
            values["mdot"],
            values["Pc"],
            P_nozzle_exit,
            fuel_temp,
            ox_temp
        )
        temp_K = cea_results["Tc_K"]
    except Exception as e:
        temp_K = None
        print(f"Error calculating CEA results: {e}")

    label_text = ""

    if hp is None:
        label_text += "Expected Horsepower: No data"
    else:
        label_text += f"Expected Horsepower: {hp:.3f} HP"

    if temp_K is not None:
        label_text += f", Chamber Temp: {temp_K:.2f} K"

    info_label.config(
        text=label_text
    )


update_display()
root.mainloop()