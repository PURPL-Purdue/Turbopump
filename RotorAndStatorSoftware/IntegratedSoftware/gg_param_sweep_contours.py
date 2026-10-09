import re
import csv
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import yaml

from turbine_design.cea_helpers import get_chamber_properties
from turbine_design.tabbed_figures import plotWindow

ROOT = Path("./output_tables/gg_param_sweep_results")
PARAM_RE = re.compile(r"mdot_([\d.]+)_OF_([\d.]+)_Pc_([\d.]+)")
EFF_RE = re.compile(r"pred_eff_([\d.]+)")

yaml_path = "../../v2params.yaml"

with open(yaml_path) as f:
    params = yaml.safe_load(f)

fuel = params["GG_fuel"]
oxidizer = params["GG_oxidizer"]

fuel_temp = params["GG_fuel_inlet_temp"] * params["R_to_K"]
ox_temp = params["GG_oxidizer_inlet_temp"] * params["R_to_K"]
P_exit = params["S_design_exit_pressure"] * params["psi_to_bar"]

cases = {}

for case_dir in ROOT.iterdir():
    if not case_dir.is_dir():
        continue

    m = PARAM_RE.fullmatch(case_dir.name)
    if not m:
        continue

    mdot, of, pc = map(float, m.groups())
    for eff_dir in case_dir.iterdir():
        m = EFF_RE.fullmatch(eff_dir.name)
        if m:
            eff = float(m.group(1))
            cases[(mdot, pc, of, eff)] = eff_dir


mdots = sorted({k[0] for k in cases})
pcs   = sorted({k[1] for k in cases})
ofs   = sorted({k[2] for k in cases})
effs  = sorted({k[3] for k in cases})


def read_parameters(path):
    data = {}
    if not path.exists():
        return data

    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            try:
                data[row["Parameter"]] = float(row["Value"])
            except (ValueError, KeyError):
                pass

    return data

cea_cache = {}


def chamber_temperature(mdot, pc, of):
    key = (mdot, pc, of)

    if key not in cea_cache:
        cea_cache[key] = get_chamber_properties(
            fuel,
            oxidizer,
            of,
            mdot,
            pc,
            P_exit,
            fuel_temp,
            ox_temp,
        )

    return cea_cache[key]["Tc_K"]


def collect(of):

    result = {
        "mdot": [],
        "pc": [],
        "hp_min": [],
        "hp_max": [],
        "temp_min": [],
        "temp_max": [],
        "turn_min": [],
        "turn_max": [],
    }

    for mdot in mdots:
        for pc in pcs:

            folders = [
                cases[(mdot, pc, of, eff)]
                for eff in effs
                if (mdot, pc, of, eff) in cases
            ]

            if not folders:
                continue

            hp = []
            turning = []

            for folder in folders:

                p = read_parameters(
                    folder / "turbine_parameters.csv"
                )

                if "Expected Horsepower (HP)" in p:
                    hp.append(p["Expected Horsepower (HP)"])

                if (
                    "Inlet Absolute Angle (deg)" in p
                    and "Outlet Absolute Angle (deg)" in p
                ):
                    turning.append(
                        p["Outlet Absolute Angle (deg)"]
                        - p["Inlet Absolute Angle (deg)"]
                    )

            temp = chamber_temperature(mdot, pc, of)

            result["mdot"].append(mdot)
            result["pc"].append(pc)

            result["hp_min"].append(min(hp) if hp else np.nan)
            result["hp_max"].append(max(hp) if hp else np.nan)

            result["temp_min"].append(temp)
            result["temp_max"].append(temp)

            result["turn_min"].append(
                min(turning) if turning else np.nan
            )
            result["turn_max"].append(
                max(turning) if turning else np.nan
            )

    return result


def make_surface(ax, x, y, z, label, alpha=0.8):

    x = np.asarray(x)
    y = np.asarray(y)
    z = np.asarray(z)

    valid = np.isfinite(z)

    ax.plot_trisurf(
        x[valid],
        y[valid],
        z[valid],
        cmap="viridis",
        alpha=alpha,
        edgecolor="none",
    )

    ax.set_xlabel("Mass Flow (lbm/s)")
    ax.set_ylabel("Chamber Pressure (bar)")
    ax.set_zlabel(label)

    ax.view_init(elev=28, azim=-125)


def add_envelope_plot(window, data, name, units, minimum, maximum):

    fig = plt.figure(figsize=(11, 8))
    ax = fig.add_subplot(111, projection="3d")

    make_surface(
        ax,
        data["mdot"],
        data["pc"],
        data[minimum],
        f"{name} {units} — minimum",
        alpha=0.65,
    )

    make_surface(
        ax,
        data["mdot"],
        data["pc"],
        data[maximum],
        f"{name} {units} — maximum",
        alpha=0.65,
    )

    ax.set_title(
        f"{name} envelope, OF = {current_of:.3f}\n"
        f"Efficiency estimates: {effs[0]:.2f}–{effs[-1]:.2f}"
    )

    window.addPlot(name, fig)


window = plotWindow("Gas Generator Parameter Sweep")

for current_of in ofs:

    data = collect(current_of)

    add_envelope_plot(
        window,
        data,
        "Horsepower",
        "(HP)",
        "hp_min",
        "hp_max",
    )

    add_envelope_plot(
        window,
        data,
        "Chamber Temperature",
        "(K)",
        "temp_min",
        "temp_max",
    )

    add_envelope_plot(
        window,
        data,
        "Flow Turning",
        "(deg)",
        "turn_min",
        "turn_max",
    )

window.show()