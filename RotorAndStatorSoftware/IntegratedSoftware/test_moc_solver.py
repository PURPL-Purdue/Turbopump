import numpy as np
from matplotlib.widgets import Slider, Button
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
import tkinter as tk
from tkinter import ttk

from turbine_design import moc_solver as moc

def draw_nozzle_on_ax(res, ax):
    """Draws the nozzle on an existing axis 'ax'."""
    ax.clear()

    if hasattr(res, "lines_plus"):
        for ln in res.lines_plus:
            if len(ln) > 1:
                ax.plot(ln[:, 0], ln[:, 1],
                        color="tab:red", lw=0.35, alpha=0.6)
        for ln in res.lines_minus:
            if len(ln) > 1:
                ax.plot(ln[:, 0], ln[:, 1],
                        color="tab:blue", lw=0.35, alpha=0.6)

    # Walls
    for W, isw, lab in ((res.upper, res.i_switch_upper, "upper"),
                        (res.lower, res.i_switch_lower, "lower")):
        ax.plot(W[:, 0], W[:, 1], "k", lw=2.2, label=f"{lab} wall")
        ax.plot(W[:isw + 1, 0], W[:isw + 1, 1],
                color="tab:green", lw=3.5)
        ax.plot(*W[isw], "o", color="tab:orange", ms=6, zorder=6)

    # Tangent extension
    if len(res.upper) > 1 and len(res.lower) > 1:
        dx = res.upper[-1, 0] - res.upper[-2, 0]
        dy = res.upper[-1, 1] - res.upper[-2, 1]

        if abs(dx) > 1e-12:
            slope = dy / dx
            x_ext = res.lower[-1, 0]
            y_ext = res.upper[-1, 1] + slope * (
                x_ext - res.upper[-1, 0]
            )

            ax.plot(
                [res.upper[-1, 0], x_ext],
                [res.upper[-1, 1], y_ext],
                "k", lw=2.5, ls="--",
                label="wall tangent extension"
            )

    # Lines
    ax.plot(res.inlet_line[:, 0], res.inlet_line[:, 1],
            "g--", lw=1.2, label="inlet line")
    ax.plot(res.exit_line[:, 0], res.exit_line[:, 1],
            "m--", lw=1.2, label="exit line")

    # Labels and title
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(f"MOC passage design (h={res.info['nu_i_deg']:.2f}°)")
    ax.grid(alpha=0.25)
    ax.legend(loc="best")

def create_gui():
    root = tk.Tk()
    root.title("MOC Nozzle Design Interactive Tool")
    root.geometry("1000x700")

    # Main plot frame
    plot_frame = ttk.Frame(root, padding="2")
    plot_frame.pack(fill=tk.BOTH, expand=True)

    fig, ax = plt.subplots(figsize=(8, 5))

    canvas = FigureCanvasTkAgg(fig, master=plot_frame)
    canvas.draw()
    canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)

    # Controls frame
    control_frame = ttk.Frame(root, padding="10")
    control_frame.pack(fill=tk.X, side=tk.BOTTOM)

    params = [
        ("Inlet Height (h_i)", "h_i", 1.0, 0.5, 2.0, float),
        ("Inlet Mach (M_i)", "M_i", 1.05, 1.05, 1.6, float),
        ("Inlet Angle (deg)", "theta_i_deg", 40, -90, 90, float),
        ("Exit Mach (M_e)", "M_e", 2.5, 1.8, 4.0, float),
        ("Exit Angle (deg)", "theta_e_deg", 60.0, -90, 90, float),
        ("Curvature Radius (r_i)", "r_i", 1.5, 1.0, 3.0, float),
        ("Data Points (n_data)", "n_data", 40, 20, 80, int),
    ]

    values = {}
    labels = {}

    # Update function
    def update_plot(var_name, value):
        values[var_name] = int(float(value)) if var_name == "n_data" else float(value)
        labels[var_name].config(text=f"{params[[p[1] for p in params].index(var_name)][0]}: {values[var_name]:.2f}")

        try:
            res = moc.design_nozzle(**values)
            draw_nozzle_on_ax(res, ax)
            canvas.draw_idle()
        except Exception as e:
            print(f"Error updating plot: {e}")

    # Sliders
    for text, var_name, default, low, high, dtype in params:
        values[var_name] = dtype(default)

        slider = ttk.Scale(
            control_frame,
            from_=low,
            to=high,
            value=default,
            orient=tk.HORIZONTAL,
            command=lambda x, name=var_name: update_plot(name, x)
        )
        slider.pack(side=tk.LEFT, padx=5)

        labels[var_name] = ttk.Label(control_frame, text=f"{text}: {default}")
        labels[var_name].pack(side=tk.LEFT, padx=2)

    # Initialize plot
    print("Initializing design...")
    res = moc.design_nozzle(**values)
    draw_nozzle_on_ax(res, ax)
    canvas.draw()

    try:
        def on_close():
            plt.close(fig)
            root.destroy()

        root.protocol("WM_DELETE_WINDOW", on_close)

        root.mainloop()
    except Exception as e:
        print(f"Error in main loop: {e}")


if __name__ == "__main__":
    USE_SLIDERS = False

    if USE_SLIDERS:
        create_gui()
    else:
        res = moc.design_nozzle(h_i=1.0, M_i=1.05, theta_i_deg=50,
                            M_e=2, theta_e_deg=60.0, r_i=1.5, n_data=10)
        moc.print_report(res)
        moc.plot_nozzle(res)
        plt.show()