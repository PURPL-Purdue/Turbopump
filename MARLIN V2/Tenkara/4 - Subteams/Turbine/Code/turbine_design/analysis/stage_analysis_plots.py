"""
Helpers for stage analysis (vel triangle and T-S diagram)
Author: Amanjyoti Mridha
"""
from __future__ import annotations

import io

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Arc, Patch
from PIL import Image
import plotly.graph_objects as go

from ..classes import Rotor, Stator, Stage, StageResult, Rotor_Thermodynamic_State, Stator_Thermodynamic_State

import dataclasses
import json
import math
import re
from datetime import datetime
from typing import Optional

GRAY_1 = "rgba(128,128,128,0.2)"
GRAY_2 = "rgba(256,256,256,0.9)"
BLUE = "rgba(31,119,180,0.9)"
LIGHT_BLUE = "rgba(31,119,180,0.28)"


def add_angle_annotation(fig, origin, angle1, angle2, radius, label):
    """
    arc for angle annotation, angle in rad
    """
    a1, a2 = np.degrees([angle1, angle2])
    start, end = min(a1, a2), max(a1, a2)
    theta = np.linspace(np.radians(start), np.radians(end), 80)

    x = origin[0] + radius * np.cos(theta)
    y = origin[1] + radius * np.sin(theta)

    fig.add_trace(go.Scatter(
        x=x, y=y, mode="lines",
        line=dict(color="black", width=1),
        hoverinfo="skip", showlegend=False,
    ))

    mid_angle = np.radians((start + end) / 2)
    label_x = origin[0] + 1.2 * radius * np.cos(mid_angle)
    label_y = origin[1] + 1.2 * radius * np.sin(mid_angle)
    fig.add_annotation(
        x=label_x, y=label_y, text=label,
        showarrow=False, font=dict(size=12, color="black"),
    )


def plot_velocity_triangles(
    v1, v2, u, w1, w2, chord_length,
    beta1, beta2, alpha1, alpha2, u2=None,
    is_rotor=True, title_str="Velocity Triangles"
):
    """
    plot vel tri
    i use 1 for in 2 for out but in labels i use 1,2 for stator and 2,3 for rotor
    """
    if u2 is None:
        u2 = u

    def vec(mag, ang):
        return np.array([mag * np.cos(ang), mag * np.sin(ang)], dtype=float)

    v1_vec, v2_vec = vec(v1, alpha1), vec(v2, alpha2)
    w1_vec, w2_vec = vec(w1, beta1), vec(w2, beta2)
    u1_vec, u2_vec = np.array([0.0, u]), np.array([0.0, u2])

    vectors = (v1_vec, v2_vec, w1_vec, w2_vec, u1_vec, u2_vec)
    max_mag = max(np.linalg.norm(vector) for vector in vectors)
    if max_mag == 0:
        raise ValueError("At least one velocity magnitude must be nonzero.")

    scale_factor = 2 * chord_length / max_mag
    v1_vec, v2_vec, w1_vec, w2_vec, u1_vec, u2_vec = (
        vector * scale_factor for vector in vectors
    )

    origin = np.zeros(2)
    fig = go.Figure()

    def arrow(start, vector, color, label, label_small):
        end = start + vector
        vec_length = np.linalg.norm(vector)
        fig.add_trace(go.Scatter(
            x=[start[0], end[0]], y=[start[1], end[1]],
            mode="lines", line=dict(color=color, width=2.5),
            name=label, hovertemplate=label + "<extra></extra>",
        ))
        fig.add_annotation(
            x=end[0], y=end[1], ax=start[0], ay=start[1],
            xref="x", yref="y", axref="x", ayref="y",
            showarrow=True, arrowhead=3, arrowsize=1.2,
            arrowwidth=2.2, arrowcolor=color, text="",
        )
        # add label at midpoint
        mid = (start + end) / 2
        direction_yoff = 1 if vector[1] >= 0 else -1
        fig.add_annotation(
            x=mid[0]-0.05*vec_length, y=mid[1]+0.05*vec_length*direction_yoff, text=label_small, showarrow=False,
            font=dict(size=12, color=color),
        )

    # in
    sub_in = "1" if not is_rotor else "2"
    if is_rotor:
        arrow(origin, w1_vec, "red", f"w{sub_in} = {w1:.3f} m/s", label_small=f"w{sub_in}")
        arrow(w1_vec, u1_vec, "blue", f"u{sub_in} = {u:.3f} m/s", label_small=f"u{sub_in}")
    arrow(origin, v1_vec, "green", f"v{sub_in} = {v1:.3f} m/s", label_small=f"v{sub_in}")

    # out
    sub_out = "2" if not is_rotor else "3"
    if is_rotor:
        arrow(origin, w2_vec, "darkred", f"w{sub_out} = {w2:.3f} m/s", label_small=f"w{sub_out}")
        arrow(w2_vec, u2_vec, "navy", f"u{sub_out} = {u2:.3f} m/s", label_small=f"u{sub_out}")
    arrow(origin, v2_vec, "darkgreen", f"v{sub_out} = {v2:.3f} m/s", label_small=f"v{sub_out}")

    tips = np.array([
        origin, v1_vec, v2_vec, w1_vec, w2_vec,
        w1_vec + u1_vec, w2_vec + u2_vec,
    ])
    span = max(np.ptp(tips[:, 0]), np.ptp(tips[:, 1]), 1e-9)
    pad = 0.15 * span

    # add angle annotations
    # note i could do latex with $...$ but easier to look up symbols
    r0 = 0.4 * chord_length
    subscripts = "₁₂" if not is_rotor else "₂₃"
    add_angle_annotation(fig, (0, 0), 0, alpha1, r0 * 1.0, f"α{subscripts[0]}")
    add_angle_annotation(fig, (0, 0), 0, alpha2, r0 * 0.8, f"α{subscripts[1]}")

    if is_rotor:
        add_angle_annotation(fig, (0, 0), 0, beta1, r0 * 0.6, f"β{subscripts[0]}")
        add_angle_annotation(fig, (0, 0), 0, beta2, r0 * 0.4, f"β{subscripts[1]}")

    if is_rotor:
        angle_info = (
            f"α₂ = {np.degrees(alpha1):.1f}°<br>"
            f"β₂ = {np.degrees(beta1):.1f}°<br>"
            f"α₃ = {np.degrees(alpha2):.1f}°<br>"
            f"β₃ = {np.degrees(beta2):.1f}°"
        )
    else:
        angle_info = (
            f"α₁ = {np.degrees(alpha1):.1f}°<br>"
            f"α₂ = {np.degrees(alpha2):.1f}°"
        )
    
    fig.add_annotation(
        x=1.02, y=0.5, xref="paper", yref="paper",
        text=angle_info, showarrow=False, align="left",
        bordercolor="lightgray", borderwidth=1, borderpad=8,
        bgcolor=GRAY_2,
    )

    fig.update_layout(
        title=title_str,
        xaxis=dict(visible=False, range=[tips[:, 0].min() - pad,
                                        tips[:, 0].max() + pad],
                   scaleanchor="y", scaleratio=1, zeroline=False),
        yaxis=dict(visible=False, range=[tips[:, 1].min() - pad,
                                        tips[:, 1].max() + pad],
                   zeroline=False),
        showlegend=True,
        legend=dict(title="Velocities", x=0.01, y=0.99),
        template="plotly_white",
        margin=dict(l=30, r=170, t=60, b=30),
    )

    return fig


def plot_stage_velocity_triangles(
    stage, res, chord_length=None, **kwargs
):
    """Convenience wrapper: rotor inlet (station 2) and exit (station 3)."""
    ex, rotor = res.extras, res.rotor_state
    chord_length = chord_length or (stage.rotor.c or 1.0)
    Wt3 = ex["Vt3"] - ex["U3"]  # = -W3*sin(beta3)
    beta3_signed = np.arctan2(Wt3, ex["Vx3"])

    return plot_velocity_triangles(
        v1=rotor.v2, v2=rotor.v3,
        u=ex["U2"], w1=rotor.w2, w2=rotor.w3,
        chord_length=chord_length,
        beta1=np.radians(rotor.beta2), beta2=beta3_signed,
        alpha1=np.radians(rotor.alpha2), alpha2=np.radians(rotor.alpha3),
        u2=ex["U3"]
    )


def plot_ts_diagram(
    stage, res, show_relative=False, show_ideal=True,
    n_extra_isobars=4,
):
    """
    Approx T-s diagram, i use avg cp, 0 reference entropy

    s(T, P) = cp*ln(T/T01) - R*ln(P/P01)

    Solid black: actual static path 01 -> 2 -> 3
    Dashed gray: isentropic paths
    Dash-dot red: stagnation path 01 -> 02 -> 03
    Dotted: static-to-stagnation links
    Thin blue curves: isobars (ish)
    """
    ex = res.extras
    cp, gas_R = ex["cp"], ex["R"]
    T01, P01 = stage.T01, stage.P01
    stator, rotor, stage_result = res.stator_state, res.rotor_state, res

    def s_of(T, P):
        return cp * np.log(T / T01) - gas_R * np.log(P / P01)

    # name -> (temperature, pressure, point category)
    pts = {
        "01": (T01, P01, "stag"),
        "2s": (stator.T2_is, stage.P2, "ideal"),
        "02srel": (rotor.T02_rel_is, rotor.P02_rel, "ideal"),
        "02rel": (rotor.T02_rel, rotor.P02_rel, "rel"),
        "2": (stator.T2, stage.P2, "static"),
        "02": (stator.T02, stator.P02, "stag"),
        "3s": (rotor.T3_is, stage.P3, "ideal"),
        "3": (rotor.T3, stage.P3, "static"),
        "03": (rotor.T03, rotor.P03, "stag"),
        "03rel": (rotor.T03_rel, rotor.P03_rel, "rel"),
        "03srel": (rotor.T03_rel_is, rotor.P03_rel, "ideal"),
    }
    if show_ideal:
        pts["3ss"] = (stage_result.T3ss, stage.P3, "ideal")
        pts["03ss"] = (
            T01 * (rotor.P03 / P01) ** ((ex["gamma"] - 1) / ex["gamma"]),
            rotor.P03, "ideal",
        )
    if show_relative:
        pts["02rel"] = (rotor.T02_rel, rotor.P02_rel, "rel")
        pts["03rel"] = (rotor.T03_rel, rotor.P03_rel, "rel")

    xy = {name: (s_of(T, P), T) for name, (T, P, _) in pts.items()}
    entropy_values = np.array([point[0] for point in xy.values()])
    temperature_values = np.array([point[1] for point in xy.values()])
    ds = np.ptp(entropy_values) or 1.0
    dT = np.ptp(temperature_values) or 1.0
    s_lo, s_hi = entropy_values.min() - 0.25 * ds, entropy_values.max() + 0.35 * ds
    T_lo, T_hi = temperature_values.min() - 0.20 * dT, temperature_values.max() + 0.15 * dT
    s_grid = np.linspace(s_lo, s_hi, 200)

    def isobar(P):
        return T01 * np.exp((s_grid + gas_R * np.log(P / P01)) / cp)

    fig = go.Figure()

    # isobars through stage states.
    key_isobars = {
        "P01": P01, "P02": stator.P02, "P2": stage.P2,
        "P3": stage.P3, "P03": rotor.P03,
    }
    if show_relative:
        key_isobars.update({"P02rel": rotor.P02_rel, "P03rel": rotor.P03_rel})

    for name, pressure in key_isobars.items():
        T_curve = isobar(pressure)
        mask = (T_curve >= T_lo) & (T_curve <= T_hi)
        if np.any(mask):
            x_curve, y_curve = s_grid[mask], T_curve[mask]
            fig.add_trace(go.Scatter(
                x=x_curve, y=y_curve, mode="lines",
                line=dict(color=BLUE, width=1),
                name=f"{name} = {pressure / 1e5:.2f} bar",
                legendgroup="isobars", showlegend=True,
                hovertemplate=(
                    f"{name} = {pressure / 1e5:.3f} bar"
                    "<br>s = %{x:.3f} J/(kg K)<br>T = %{y:.2f} K<extra></extra>"
                ),
            ))
            fig.add_annotation(
                x=x_curve[-1], y=y_curve[-1],
                text=f"{name}={pressure / 1e5:.2f} bar",
                showarrow=False, font=dict(size=10, color=BLUE),
                xanchor="right", yanchor="bottom",
            )

    # Additional logarithmically spaced isobars.
    if n_extra_isobars > 0:
        Pmin = min(stage.P3, rotor.P03)
        Pmax = max(P01, stator.P02)
        for index, pressure in enumerate(
            np.geomspace(Pmin, Pmax, n_extra_isobars + 2)[1:-1]
        ):
            T_curve = isobar(pressure)
            mask = (T_curve >= T_lo) & (T_curve <= T_hi)
            if np.any(mask):
                fig.add_trace(go.Scatter(
                    x=s_grid[mask], y=T_curve[mask], mode="lines",
                    line=dict(color=LIGHT_BLUE, width=0.8,
                              dash="dash"),
                    name="Additional isobars", legendgroup="extra_isobars",
                    showlegend=(index == 0), hoverinfo="skip",
                ))

    def add_path(a, b, name, color, dash="solid", width=1.5, legendgroup=None):
        fig.add_trace(go.Scatter(
            x=[xy[a][0], xy[b][0]], y=[xy[a][1], xy[b][1]],
            mode="lines", name=name,
            line=dict(color=color, dash=dash, width=width),
            legendgroup=legendgroup or name,
            hovertemplate=(
                f"{a} → {b}<br>s = %{{x:.3f}} J/(kg K)"
                "<br>T = %{y:.2f} K<extra></extra>"
            ),
        ))

    # Isentropic path
    if show_ideal:
        add_path("01", "3ss", "Isentropic paths", "gray", "dash", 1.4, "ideal")
    else:
        add_path("01", "2s", "Isentropic paths", "gray", "dash", 1.4, "ideal")
    add_path("2", "3s", "Isentropic paths", "gray", "dash", 1.4, "ideal")

    # static path
    add_path("01", "2", "Actual static path", "black", "solid", 2.5, "static")
    add_path("2", "3", "Actual static path", "black", "solid", 2.5, "static")

    # Stagnation path
    add_path("01", "02", "Stagnation path", "red", "dashdot", 1.8, "stagnation")
    add_path("02", "03", "Stagnation path", "red", "dashdot", 1.8, "stagnation")

    # static to stagnation links
    add_path("2", "02", "Static → stagnation links", "black", "dot", 1.2, "links")
    add_path("3", "03", "Static → stagnation links", "black", "dot", 1.2, "links")

    if show_relative:
        add_path("2", "02rel", "Relative-frame paths", "green", "dot", 1.2, "relative")
        add_path("3", "03rel", "Relative-frame paths", "green", "dot", 1.2, "relative")
        add_path("02rel", "03rel", "Relative-frame paths", "green", "dashdot", 1.5, "relative")

    # State markers and labels.
    marker_styles = {
        "stag": dict(symbol="square", color="red", size=9),
        "static": dict(symbol="circle", color="black", size=9),
        "ideal": dict(symbol="circle-open", color="gray", size=10),
        "rel": dict(symbol="diamond", color="green", size=9),
    }
    for name, (entropy, temperature) in xy.items():
        category = pts[name][2]
        fig.add_trace(go.Scatter(
            x=[entropy], y=[temperature], mode="markers+text",
            text=[name], textposition="top right",
            marker=marker_styles[category],
            name=f"State {name}", showlegend=False,
            hovertemplate=(
                f"{name}<br>s = %{{x:.3f}} J/(kg K)"
                "<br>T = %{y:.2f} K<extra></extra>"
            ),
        ))

    fig.update_layout(
        title=(
            "Stage T-s diagram"
            f" (ηtt={res.eta_tt:.3f}, ηts={res.eta_ts:.3f}, "
            f"gamma={ex['gamma']:.3f})"
        ),
        xaxis=dict(
            title="s - s01  [J/(kg K)]",
            range=[s_lo, s_hi], showgrid=True, gridcolor=GRAY_1,
            zeroline=False,
        ),
        yaxis=dict(
            title="T  [K]", range=[T_lo, T_hi],
            showgrid=True, gridcolor=GRAY_1,
            zeroline=False,
        ),
        template="plotly_white",
        hovermode="closest",
        legend=dict(groupclick="togglegroup"),
        margin=dict(l=80, r=40, t=80, b=70),
    )

    return fig
