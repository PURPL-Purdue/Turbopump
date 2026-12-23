"""
Files for CAD and for other runs. No physics here; the run scripts call these.
Every file gets the run's provenance stamp (util/provenance.py).

    write_contour_dxf       output/contour.dxf: wall, channel floor, channel top, outer jacket for NX
    write_channel_section_dxf  output/channel_section.dxf: YZ channel cutter at x = 0 for NX sweep + CHT sector wedge
    write_channel_geometry  output/channel_geometry.csv: N, w(x), h(x) on the wall they
                            were sized for, the input format of the wall temp solver
    write_gas_bc_fluent     output/gas_bc_fluent.csv: converged 1D h_g(x), T_r(x) at (x, 0, r)
                            as a Fluent CSV point profile, matching scripts/build_regen_sector.py (+Z radial)
    write_gas_bc_bartz_fluent  output/gas_bc_bartz.csv: wall-T-independent Bartz h_ref(x),
                            T_inf(x), T_r(x) at (x, 0, r) for live h_g(T_w) in Fluent
"""
import math
import numpy as np

from engine.contour import wall_angle
from heat_transfer.gas_side import bartz_href
from util import provenance as prov


def write_contour_dxf(path, d, t_w=None, x=None, r=None, h=None, t_jacket=None):
    """
    Half-section contour for NX, mm, in the XY plane (X along the engine
    axis, Y = radius, x = 0 at the injector face).

    Every offset is perpendicular to the wall, so the wall is t_w thick, the
    channel h tall, and the outer closeout jacket t_jacket thick everywhere.

    Layers:
        WALL           gas-side wall, exact: 2 lines, 2 arcs, and the bell as a
                       degree-2 spline with control points N, Q, E (the exact
                       Bezier the solver uses)
        CHANNEL_FLOOR  wall offset by t_w. Lines stay lines and arcs stay
                       concentric arcs (radius R - t_w). The sharp
                       cylinder->cone corner leaves a gap on the outside, which
                       is filled with an arc of radius t_w about the corner, so
                       every floor point is exactly t_w from the wall. The bell
                       floor is a fitted spline: the offset of a parabola isn't a
                       parabola.
        CHANNEL_TOP    wall offset by t_w + h(x) at each station (x, r, h), the
                       same corner fill, then one fitted spline. h varies, so it
                       has no exact form.
        OUTER_WALL     outer jacket / closeout surface, wall offset by
                       t_w + h(x) + t_jacket (when h and t_jacket > 0 are given),
                       using the same corner fill and fitted spline.
    """
    import ezdxf
    from ezdxf.math import fit_points_to_cad_cv

    mm = 1e3
    doc = ezdxf.new("R2010")
    doc.header["$INSUNITS"] = 4                       # 4 = millimetres
    msp = doc.modelspace()
    xt, Rc, Rt, x0 = d["x_t"], d["Rc"], d["Rt"], d["x0"]
    th_c = math.radians(d["theta_conv_deg"])
    (xN, rN), (xQ, rQ), (xE, rE) = d["N"], d["Q"], d["E"]
    P = lambda px, py: (px * mm, py * mm)

    def fitted_spline(pts, t0, t1, a):
        """Cubic spline through pts (m), with the end tangent directions t0, t1."""
        bs = fit_points_to_cad_cv([(px * mm, py * mm, 0) for px, py in pts],
                                  tangents=[(t0[0], t0[1], 0), (t1[0], t1[1], 0)])
        msp.add_spline(dxfattribs=a).apply_construction_tool(bs)

    def corner_fan(off, n=12):
        """Points on the arc of radius off about the cylinder->cone corner."""
        return [(x0 - off * math.sin(p), Rc + off * math.cos(p))
                for p in np.linspace(0, -th_c, n)]

    def add_offset_wall(layer, off):
        doc.layers.add(layer)
        a = dict(layer=layer)
        s, c = math.sin(th_c), math.cos(th_c)          # cone normal is (s, c)
        R_conv = d.get("R_conv", 0.0)
        x0_end = d.get("x0_end", x0)
        r0_end = d.get("r0_end", Rc)
        msp.add_line(P(0, Rc + off), P(x0, Rc + off), dxfattribs=a)             # cylinder
        if R_conv + off > 0:
            # Shoulder arc centre sits inside the chamber at (x0, Rc - R_conv),
            # so offsetting outward keeps the centre and grows radius to R_conv + off.
            msp.add_arc(P(x0, Rc - R_conv), (R_conv + off) * mm,
                        90 - d["theta_conv_deg"], 90, dxfattribs=a)             # shoulder blend
        if d["x1"] - x0_end > 1e-12:
            msp.add_line(P(x0_end + off * s, r0_end + off * c),
                         P(d["x1"] + off * s, d["r1"] + off * c), dxfattribs=a)  # convergent cone
        # Both arc centres sit above the throat, on the coolant side, so the
        # offset arcs keep the centre and shrink by off. 270 deg = throat.
        msp.add_arc(P(xt, Rt + d["R_up"]), (d["R_up"] - off) * mm,
                    270 - d["theta_conv_deg"], 270, dxfattribs=a)               # upstream arc
        msp.add_arc(P(xt, Rt + d["R_dn"]), (d["R_dn"] - off) * mm,
                    270, 270 + d["theta_n_deg"], dxfattribs=a)                  # downstream arc
        if off == 0:
            msp.add_open_spline([P(xN, rN), P(xQ, rQ), P(xE, rE)],
                                degree=2, dxfattribs=a)                         # bell, exact
        else:
            t = np.linspace(0, 1, 200)
            bx = (1 - t)**2 * xN + 2 * (1 - t) * t * xQ + t**2 * xE
            br = (1 - t)**2 * rN + 2 * (1 - t) * t * rQ + t**2 * rE
            dx = 2 * (1 - t) * (xQ - xN) + 2 * t * (xE - xQ)
            dr = 2 * (1 - t) * (rQ - rN) + 2 * t * (rE - rQ)
            L = np.hypot(dx, dr)
            pts = list(zip(bx - off * dr / L, br + off * dx / L))
            th_n, th_e = math.radians(d["theta_n_deg"]), math.radians(d["theta_e_deg"])
            fitted_spline(pts, (math.cos(th_n), math.sin(th_n)),
                          (math.cos(th_e), math.sin(th_e)), a)                  # bell, fitted

    def add_variable_offset_spline(layer, off):
        doc.layers.add(layer)
        phi = wall_angle(x, d)
        px, pr = x - off * np.sin(phi), r + off * np.cos(phi)
        if d.get("R_conv", 0.0) > 0:
            pts = list(zip(px, pr))
        else:
            before = x <= x0
            pts = (list(zip(px[before], pr[before]))
                   + corner_fan(float(np.interp(x0, x, off)))
                   + list(zip(px[~before], pr[~before])))
        pts = [p for i, p in enumerate(pts)                                     # drop repeats
               if i == 0 or math.dist(p, pts[i - 1]) > 1e-9]
        fitted_spline(pts, (1.0, 0.0), (math.cos(phi[-1]), math.sin(phi[-1])),
                      dict(layer=layer))

    add_offset_wall("WALL", 0.0)
    if t_w is not None:
        add_offset_wall("CHANNEL_FLOOR", t_w)
    if h is not None:
        h_arr = np.asarray(h)
        add_variable_offset_spline("CHANNEL_TOP", t_w + h_arr)
        if t_jacket is not None and t_jacket > 0:
            add_variable_offset_spline("OUTER_WALL", t_w + h_arr + t_jacket)

    # What made this file: DXF custom header properties (metadata, no geometry,
    # so NX import is unaffected). Read with ezdxf: doc.header.custom_vars
    for k, v in prov.stamp().items():
        doc.header.custom_vars.append(f"regen_{k}", str(v))
    doc.header.custom_vars.append("regen_inputs", prov.inputs_file())

    path.parent.mkdir(exist_ok=True)
    doc.saveas(path)
    prov.record(path)
    print(f"  Contour DXF written to {path}")


def write_channel_section_dxf(path, d, t_w, w, h, N, overshoot=4e-3):
    """
    Channel cross-section cutter sketch at the injector face (x = 0) for NX,
    mm, placed directly on the 3D YZ plane (X = 0, Y = radial, Z = circumferential)
    so it meets the start of contour.dxf's CHANNEL_FLOOR at (0, Rc + t_w, 0)
    with zero rotation on import.

    Uses explicit 3D LINE entities (no 2D LWPOLYLINE / OCS ambiguity).

    Layers:
        CHANNEL_CUTTER  4 closed-loop lines of width w (along Z), bottom at
                        Y = r_floor = Rc + t_w, height max(h) + overshoot so it
                        cleanly clears CHANNEL_TOP everywhere when swept
                        perpendicular along CHANNEL_FLOOR. Subtract from the
                        WALL->CHANNEL_TOP revolved body BEFORE uniting the outer
                        closeout (CHANNEL_TOP->OUTER_WALL); intersect with
                        CHANNEL_FLOOR->CHANNEL_TOP for the CHT fluid.
        CENTERLINE      radial symmetry line from the axis (0, 0, 0) along +Y
        SECTOR_WEDGE    two radial lines from (0, 0, 0) on X = 0 at +/- 180/N deg
                        around +Y (exact 1-channel periodic slice angle for CHT)
    """
    import ezdxf

    mm = 1e3
    doc = ezdxf.new("R2010")
    doc.header["$INSUNITS"] = 4                       # 4 = millimetres
    msp = doc.modelspace()

    r_floor = d["Rc"] + t_w
    h_cut = float(np.max(h)) + overshoot
    r_top_cut = r_floor + h_cut
    r_ref = r_top_cut + 2e-3                          # +2 mm past cutter for ref lines

    # Closed rectangle cutter on YZ plane (X = 0, Y = radial, Z = circumferential)
    doc.layers.add("CHANNEL_CUTTER")
    hw = 0.5 * w
    corners = [
        (0.0, r_floor * mm,   -hw * mm),
        (0.0, r_floor * mm,    hw * mm),
        (0.0, r_top_cut * mm,  hw * mm),
        (0.0, r_top_cut * mm, -hw * mm),
    ]
    for i in range(4):
        msp.add_line(corners[i], corners[(i + 1) % 4], dxfattribs=dict(layer="CHANNEL_CUTTER"))

    # Radial centerline from engine axis (0, 0, 0) along +Y (matching contour.dxf radial axis)
    doc.layers.add("CENTERLINE")
    msp.add_line((0.0, 0.0, 0.0), (0.0, r_ref * mm, 0.0), dxfattribs=dict(layer="CENTERLINE"))

    # 1-channel periodic sector wedge (+/- 180 / N deg around +Y on the X = 0 YZ plane)
    doc.layers.add("SECTOR_WEDGE")
    half_ang = math.pi / N
    for sign in (-1.0, 1.0):
        msp.add_line(
            (0.0, 0.0, 0.0),
            (0.0, r_ref * math.cos(half_ang) * mm, sign * r_ref * math.sin(half_ang) * mm),
            dxfattribs=dict(layer="SECTOR_WEDGE"),
        )

    for k, v in prov.stamp().items():
        doc.header.custom_vars.append(f"regen_{k}", str(v))
    doc.header.custom_vars.append("regen_inputs", prov.inputs_file())
    doc.header.custom_vars.append("regen_N_channels", str(N))
    doc.header.custom_vars.append("regen_w_mm", f"{w * mm:.4f}")
    doc.header.custom_vars.append("regen_h_cutter_mm", f"{h_cut * mm:.4f}")

    path.parent.mkdir(exist_ok=True)
    doc.saveas(path)
    prov.record(path)
    print(f"  Channel section DXF written to {path}  "
          f"(YZ plane X=0, w {w*mm:.2f} x {h_cut*mm:.2f} mm, sector +/-{math.degrees(half_ang):.2f} deg, N={N})")


def write_channel_geometry(path, x, r, N, chan):
    """
    Channel geometry on the wall it was sized for: x, wall radius r, width w and
    height h at every station, mm, plus the channel count. Read back with
    jacket.geometry.read_channel_geometry (the wall temp solver's geometry_file).
    Copy it and edit w_mm / h_mm to try a modified channel (rounded or smoothed
    heights, printer limits) without re-sizing.
    """
    mm = 1e3
    path.parent.mkdir(exist_ok=True)
    data = np.column_stack([x, r, chan["w"], chan["h"]]) * mm
    np.savetxt(path, data, delimiter=",", fmt="%.6f",
               header=f"# {prov.stamp_line()}\n# inputs: {prov.inputs_file()}\n"
                      f"# N_channels: {N}\n"
                      "x_mm,r_mm,w_mm,h_mm", comments="")
    prov.record(path)
    print(f"  Channel geometry written to {path}")


def write_gas_bc_fluent(path, x, r, gas, out):
    """
    Hot-gas boundary condition for a Fluent CHT model, as a Fluent CSV point
    profile (Fluent User's Guide 2026 R1, sec. 8.9.2.2: a [Name] line, a [Data]
    line, then a comma-separated header and rows; SI units when there are no
    optional sections).

    Profile "gas-bc", one point per station on the gas-side wall at (x, 0, r):
    x along the engine axis from the injector face, radius on +Z (XZ plane,
    matching scripts/build_regen_sector.py / regen_sector.dsco), in metres. Fields:
        h-g      Bartz h_g, W/m^2-K, at this run's converged 1D T_wg
        t-r      recovery temperature, K: the free-stream temperature of the
                 wall's convection BC, q = h_g (T_r - T_wall)
        q-1d     1D heat flux, W/m^2             (for comparing with the CHT result)
        t-wg-1d  1D gas-side wall temperature, K (same)
    With 2D conduction on, h-g, q-1d and t-wg-1d are averages over the channel pitch.
    No stamp inline: the reader only looks for the sections above, so the file
    is covered by inputs_used.yaml instead.
    """
    path.parent.mkdir(exist_ok=True)
    data = np.column_stack([x, np.zeros_like(x), r, out["h_g"], gas["T_r"],
                            out["q"], out.get("T_wg_avg", out["T_wg"])])
    np.savetxt(path, data, delimiter=",", fmt="%.8g",
               header="[Name]\ngas-bc\n[Data]\nx,y,z,h-g,t-r,q-1d,t-wg-1d", comments="")
    prov.record(path)
    print(f"  Fluent hot-wall profile written to {path}")


def write_gas_bc_bartz_fluent(path, x, r, gas, hg_margin=1.0):
    """
    Wall-temperature-coupled Bartz hot-gas profile for Fluent CHT, as a Fluent
    CSV point profile ("gas-bartz") on the gas-side wall at (x, 0, r) in metres
    (+Z radial outward, matching scripts/build_regen_sector.py / regen_sector.dsco).

    Fields:
        h-ref   hg_margin * bartz_href(gas), W/m^2-K (Bartz Eq. 6.13 at T_am = T0)
        t-inf   static hot-gas temperature T_inf, K
        t-r     recovery temperature T_r, K

    In Fluent, evaluate live wall-temperature-dependent Bartz h_g(T_w) via:
        h_g(T_w) = h-ref * ((0.5 * (t-inf + T_w)) / T0)^(-(0.8 - 0.2 * omega))
    with T0 = gas["T0"] and exponent = 0.8 - 0.2 * gas["omega"].
    No stamp inline: covered by inputs_used.yaml instead.
    """
    path.parent.mkdir(exist_ok=True)
    h_ref = hg_margin * bartz_href(gas)
    data = np.column_stack([x, np.zeros_like(x), r, h_ref, gas["T"], gas["T_r"]])
    np.savetxt(path, data, delimiter=",", fmt="%.8g",
               header="[Name]\ngas-bartz\n[Data]\nx,y,z,h-ref,t-inf,t-r", comments="")
    prov.record(path)
    exp_tam = 0.8 - 0.2 * gas["omega"]
    margin_note = f", hg_margin={hg_margin:.2f}x" if hg_margin != 1.0 else ""
    print(f"  Fluent Bartz profile written to {path}  "
          f"(T0={gas['T0']:.2f} K, exp={exp_tam:.6f}{margin_note})")
