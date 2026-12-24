"""
Generate a 1-channel (or half-channel with `--half`) symmetric CHT sector of the
regen chamber directly from output/channel_geometry.csv and regen.yaml, then run
headless ANSYS Discovery to tag all Named Selections and apply Share Topology ->
output/regen_sector.dsco (or output/regen_sector_half.dsco).

Coordinate frame (mm in STEP, metres in JSON manifest & Fluent):
    X   engine axis, x = 0 at injector face -> L_total at nozzle exit
    +Z  radial outward along channel centreline (matches output/gas_bc_fluent.csv)
    Y   circumferential across the channel width: [-w/2, +w/2] full, [0, +w/2] half

Bodies:
    solid  wall -> outer jacket wedge ([-180/N, +180/N] full, [0, +180/N] half), minus channel
    fluid  channel volume + straight tangent inlet/outlet extensions

Named Selections created in output/regen_sector[_half].dsco:
    hot_wall         gas-side wall (apply gas-bc profile in Fluent)
    jacket_wall      outer closeout jacket surface (adiabatic)
    symmetry         full mode: both +/- 180/N deg wedge planes on solid (auto-typed)
    symmetry_solid   half mode: +180/N deg land plane + Y=0 liner/jacket planes (auto-typed)
    symmetry_fluid   half mode: Y=0 channel & extension centreline planes (auto-typed)
    solid_ends       injector (x=0) and nozzle-exit solid end faces (adiabatic)
    coolant_inlet    end face of inlet fluid extension (auto-typed velocity-inlet)
    coolant_outlet   end face of outlet fluid extension (auto-typed pressure-outlet)
    extension_walls  outer adiabatic walls of both fluid extensions
    (Shared channel wetted walls become one coupled fluid-solid wall automatically.)

Run (using the CAD venv):
    .venv-cad\\Scripts\\python.exe scripts\\build_regen_sector.py
    .venv-cad\\Scripts\\python.exe scripts\\build_regen_sector.py --half
"""
from __future__ import annotations

import argparse
import json
import math
import os
import pathlib
import re
import subprocess
import sys

import build123d as bd
import numpy as np
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Fuse


ROOT = pathlib.Path(__file__).resolve().parents[1]
TMP_DIR = ROOT / "output" / "_cad_tmp"
DEFAULT_CSV = ROOT / "output" / "channel_geometry.csv"
DEFAULT_YAML = ROOT / "regen.yaml"
DEFAULT_STEP = TMP_DIR / "regen_sector.step"
DEFAULT_DSCO = ROOT / "output" / "regen_sector.dsco"
DEFAULT_MANIFEST = TMP_DIR / "regen_face_tags.json"
DISCOVERY_SCRIPT = ROOT / "scripts" / "discovery_tag_and_share.py"


def find_discovery_exe(explicit: pathlib.Path | None = None) -> pathlib.Path:
    """Locate ANSYS Discovery.exe via CLI arg, env vars (AWP_ROOT*), or standard install path."""
    if explicit is not None:
        if explicit.exists():
            return explicit
        raise FileNotFoundError(f"Specified Discovery executable not found: {explicit}")

    env_exe = os.environ.get("ANSYS_DISCOVERY_EXE")
    if env_exe and pathlib.Path(env_exe).exists():
        return pathlib.Path(env_exe)

    awp_keys = sorted((k for k in os.environ if re.fullmatch(r"AWP_ROOT\d+", k)), reverse=True)
    for k in awp_keys:
        cand = pathlib.Path(os.environ[k]) / "Discovery" / "Discovery.exe"
        if cand.exists():
            return cand

    ansys_root = pathlib.Path(r"C:\Program Files\ANSYS Inc")
    if ansys_root.exists():
        cands = sorted(ansys_root.glob("v*/Discovery/Discovery.exe"), reverse=True)
        if cands:
            return cands[0]

    raise FileNotFoundError(
        "ANSYS Discovery.exe not found. Install ANSYS Discovery or pass --discovery-exe <path>."
    )


def read_jacket_yaml(yaml_path: pathlib.Path) -> dict:
    """Read the jacket keys needed for CAD without requiring PyYAML in .venv-cad."""
    text = yaml_path.read_text(encoding="utf-8")

    def pull(key: str, cast):
        m = re.search(rf"^\s*{re.escape(key)}\s*:\s*([^\s#]+)", text, re.MULTILINE)
        if not m:
            raise ValueError(f"Key '{key}' not found in {yaml_path}")
        raw = m.group(1).strip()
        if cast is bool:
            return raw.lower() == "true"
        return cast(raw)

    return {
        "t_w_mm": pull("t_w_mm", float),
        "t_jacket_mm": pull("t_jacket_mm", float),
        "counterflow": pull("counterflow", bool),
    }


def read_channel_csv(csv_path: pathlib.Path) -> tuple[int, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Read output/channel_geometry.csv -> (N, x_mm, r_mm, w_mm, h_mm)."""
    lines = csv_path.read_text(encoding="utf-8").splitlines()
    N = None
    for line in lines:
        if line.startswith("#") and "N_channels:" in line:
            N = int(line.split("N_channels:")[1].strip())
    if N is None:
        raise ValueError(f"{csv_path}: missing '# N_channels: <n>' header")
    i_head = next(i for i, l in enumerate(lines) if l.strip() and not l.startswith("#"))
    cols = [c.strip() for c in lines[i_head].split(",")]
    data = np.loadtxt(lines[i_head + 1:], delimiter=",", ndmin=2)
    return (
        N,
        data[:, cols.index("x_mm")],
        data[:, cols.index("r_mm")],
        data[:, cols.index("w_mm")],
        data[:, cols.index("h_mm")],
    )


def wall_normals_xz(x: np.ndarray, r: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Smooth outward wall normals (nx, nz) in the XZ plane along (x, r), plus the
    bell exit wall angle theta_e [rad]. Uses non-uniform np.gradient(r, x) so
    the snapped throat station stays exact with zero offset-curve cusps.
    """
    drdx = np.gradient(r, x)
    # Cylindrical injector start has exact zero slope
    if abs(r[1] - r[0]) < 1e-9:
        drdx[0] = 0.0
    # Exit tangent from the last segment (clean bell exit slope)
    theta_e = math.atan2(r[-1] - r[-2], x[-1] - x[-2])
    drdx[-1] = math.tan(theta_e)
    L = np.hypot(1.0, drdx)
    # Tangent = (1, drdx) / L -> outward normal in XZ (toward +Z) = (-drdx, 1) / L
    nx, nz = -drdx / L, 1.0 / L
    return nx, nz, theta_e


def check_offset_curves(
    x: np.ndarray,
    r: np.ndarray,
    named_offsets: list[tuple[str, np.ndarray, np.ndarray, np.ndarray]],
) -> None:
    """
    Guard against self-intersecting offset curves (cusps / fold-backs), which
    happen where outward offset >= concave wall radius of curvature (e.g. near
    the downstream throat arc R_down = 0.382 Rt).
    """
    drdx = np.gradient(r, x)
    d2rdx2 = np.gradient(drdx, x)
    # Signed curvature: kappa > 0 where wall is concave toward the coolant (+Z)
    kappa = d2rdx2 / np.power(1.0 + drdx**2, 1.5)

    for name, off, xo, _zo in named_offsets:
        dx_off = np.diff(xo)
        bad_fold = np.where(dx_off <= 0.0)[0]
        if bad_fold.size > 0:
            i = int(bad_fold[0])
            raise ValueError(
                f"Offset curve '{name}' folds back on itself at x={x[i]:.2f} mm "
                f"(offset={off[i]:.2f} mm, dx={dx_off[i]:.4f} mm). "
                f"Reduce throat channel height or outer jacket thickness."
            )
        concave = kappa > 1e-6
        if np.any(concave):
            R_curv = 1.0 / kappa[concave]
            ratio = off[concave] / R_curv
            k_max = int(np.argmax(ratio))
            idx_max = int(np.nonzero(concave)[0][k_max])
            if ratio[k_max] >= 0.98:
                raise ValueError(
                    f"Offset curve '{name}' reaches/exceeds wall radius of curvature at "
                    f"x={x[idx_max]:.2f} mm (offset={off[idx_max]:.2f} mm >= "
                    f"R_curv={R_curv[k_max]:.2f} mm)."
                )
            if ratio[k_max] > 0.85:
                print(
                    f"  WARNING: '{name}' offset ({off[idx_max]:.2f} mm) is "
                    f"{ratio[k_max]*100:.0f}% of concave wall curvature radius "
                    f"({R_curv[k_max]:.2f} mm) at x={x[idx_max]:.2f} mm"
                )


def make_xz_bspline(xs: np.ndarray, zs: np.ndarray, tol_mm: float = 1e-3) -> bd.Edge:
    """
    Fit a smooth cubic NURBS curve in the XZ plane (Y = 0) through (xs, zs)
    within tol_mm.
    """
    pts = [(float(xv), 0.0, float(zv)) for xv, zv in zip(xs, zs)]
    return bd.Edge.make_spline_approx(pts, tol=tol_mm, min_deg=3, max_deg=3)


def make_revolved_band(
    x_in: np.ndarray,
    z_in: np.ndarray,
    x_out: np.ndarray,
    z_out: np.ndarray,
    half_angle_deg: float,
    half_sector: bool = False,
) -> bd.Solid:
    """
    Build a revolved solid sector around X:
      half_sector=False : symmetric [-half_angle_deg, +half_angle_deg] about Y=0
      half_sector=True  : Y >= 0 half-sector spanning [0, +half_angle_deg] toward +Y
    """
    e_in = make_xz_bspline(x_in, z_in)
    e_out = make_xz_bspline(x_out, z_out)
    # Connect exact curve endpoints so the 4-edge wire is watertight with zero gap
    e_start = bd.Edge.make_line(e_in.position_at(0.0), e_out.position_at(0.0))
    e_end = bd.Edge.make_line(e_in.position_at(1.0), e_out.position_at(1.0))

    wire = bd.Wire([e_in, e_end, e_out, e_start])
    face = bd.Face(wire)
    # Rotating (0, 0, +r) by -alpha around +X places it at (0, +r*sin(alpha), +r*cos(alpha))
    # (in the +Y, +Z quadrant). Sweeping +alpha returns to Y=0 (half); +2*alpha sweeps to -Y (full).
    face_rot = face.rotate(bd.Axis.X, -half_angle_deg)
    arc = half_angle_deg if half_sector else 2.0 * half_angle_deg
    solid = bd.revolve(face_rot, axis=bd.Axis.X, revolution_arc=arc)
    if isinstance(solid, bd.ShapeList):
        solid = solid[0]
    return solid


def fuse_keep_seams(*solids: bd.Solid) -> bd.Solid:
    """Boolean-union solids into one solid WITHOUT unifying coplanar faces across seams."""
    acc = solids[0].wrapped
    for s in solids[1:]:
        fuser = BRepAlgoAPI_Fuse(acc, s.wrapped)
        fuser.Build()
        if not fuser.IsDone():
            raise RuntimeError("BRepAlgoAPI_Fuse failed")
        acc = fuser.Shape()
    out = bd.Shape(acc).solids()
    if len(out) != 1:
        raise RuntimeError(f"Expected 1 fused fluid solid, got {len(out)}")
    return out[0]


def intersect_keep_seams(a: bd.Solid, b: bd.Solid) -> bd.Solid:
    """Boolean-intersect two solids into one solid WITHOUT unifying coplanar faces across seams."""
    op = BRepAlgoAPI_Common(a.wrapped, b.wrapped)
    op.Build()
    if not op.IsDone():
        raise RuntimeError("BRepAlgoAPI_Common failed")
    out = bd.Shape(op.Shape()).solids()
    if len(out) != 1:
        raise RuntimeError(f"Expected 1 intersected solid, got {len(out)}")
    return out[0]


def face_bbox_entry(body_name: str, face: bd.Face, tag_name: str) -> dict:
    bb = face.bounding_box()
    c = face.center()
    return {
        "body": body_name,
        "name": tag_name,
        "bbox_min_m": [bb.min.X * 1e-3, bb.min.Y * 1e-3, bb.min.Z * 1e-3],
        "bbox_max_m": [bb.max.X * 1e-3, bb.max.Y * 1e-3, bb.max.Z * 1e-3],
        "center_m": [c.X * 1e-3, c.Y * 1e-3, c.Z * 1e-3],
        "area_m2": float(face.area) * 1e-6,
    }


def point_curve_dist_xz(x_val: float, z_val: float, cx: np.ndarray, cz: np.ndarray) -> float:
    return float(np.min(np.hypot(cx - x_val, cz - z_val)))


def build_sector(
    csv_path: pathlib.Path,
    yaml_path: pathlib.Path,
    step_path: pathlib.Path,
    manifest_path: pathlib.Path,
    dsco_path: pathlib.Path,
    ext_inlet_dh: float = 10.0,
    ext_outlet_dh: float = 8.0,
    half_sector: bool = False,
) -> dict:
    jk = read_jacket_yaml(yaml_path)
    N, x, r, w_arr, h = read_channel_csv(csv_path)

    if np.ptp(w_arr) > 1e-4:
        raise ValueError(
            f"Variable channel width w(x) ({w_arr.min():.3f}-{w_arr.max():.3f} mm) "
            f"not yet supported by slab cutter"
        )
    w = float(w_arr[0])
    t_w = jk["t_w_mm"]
    t_jacket = jk["t_jacket_mm"]
    counterflow = jk["counterflow"]
    half_angle_deg = 180.0 / N
    half_angle_rad = math.pi / N

    # Check channel fits cleanly inside wedge at throat
    r_floor_min = float(np.min(r)) + t_w
    half_arc_min = r_floor_min * math.sin(half_angle_rad)
    if 0.5 * w >= half_arc_min:
        raise ValueError(
            f"Channel half-width {0.5*w:.3f} mm >= wedge half-span {half_arc_min:.3f} mm at throat"
        )

    nx, nz, theta_e = wall_normals_xz(x, r)

    x_wall, z_wall = x, r
    off_flr = np.full_like(h, t_w)
    off_top = t_w + h
    off_out = t_w + h + t_jacket
    x_flr, z_flr = x + off_flr * nx, r + off_flr * nz
    x_top, z_top = x + off_top * nx, r + off_top * nz
    x_out, z_out = x + off_out * nx, r + off_out * nz

    check_offset_curves(
        x,
        r,
        [
            ("CHANNEL_FLOOR", off_flr, x_flr, z_flr),
            ("CHANNEL_TOP", off_top, x_top, z_top),
            ("OUTER_WALL", off_out, x_out, z_out),
        ],
    )

    mode_str = "half-channel sector (Y >= 0, 0 to +{:.3f} deg)".format(half_angle_deg) if half_sector else (
        "1-channel sector (+/-{:.3f} deg)".format(half_angle_deg)
    )
    print(f"Building {mode_str}: N={N}, "
          f"w={w:.3f} mm, h=[{h.min():.3f}, {h.max():.3f}] mm, "
          f"t_w={t_w:.2f} mm, t_jacket={t_jacket:.2f} mm, exit angle={math.degrees(theta_e):.2f} deg")

    # Always build the clean un-mirrored full 1-channel sector first (proven clean STEP for Discovery)
    full_wedge = make_revolved_band(x_wall, z_wall, x_out, z_out, half_angle_deg, half_sector=False)
    chan_band = make_revolved_band(x_flr, z_flr, x_top, z_top, half_angle_deg, half_sector=False)

    # Parallel-wall channel cutter: slab y in [-w/2, +w/2] covering the whole contour
    x_lo = float(np.min(x_out)) - 50.0
    x_hi = float(np.max(x_wall)) + 50.0
    z_hi = float(np.max(z_out)) + 50.0
    slab = bd.Solid.make_box(x_hi - x_lo, w, z_hi, bd.Plane((x_lo, -0.5 * w, 0.0)))

    fluid_core = chan_band.intersect(slab)
    if isinstance(fluid_core, bd.ShapeList):
        fluid_core = fluid_core[0]

    # Identify injector (x=0) and nozzle-exit (x=x_E) end faces of fluid_core.
    # The 4 wetted walls span the full axial length L_axial; end faces span << L_axial.
    L_axial = float(x[-1] - x[0])
    end_span_lim = 0.2 * L_axial
    core_faces = list(fluid_core.faces())
    end_candidates = [f for f in core_faces if (f.bounding_box().max.X - f.bounding_box().min.X) < end_span_lim]
    if len(end_candidates) != 2:
        raise RuntimeError(f"Expected 2 end faces on fluid_core, found {len(end_candidates)}")
    end_candidates.sort(key=lambda f: f.center().X)
    inj_face, exit_face = end_candidates

    # Hydraulic diameters (always full-channel Dh, since Y=0 is a symmetry plane, not a wall)
    Dh_inj = 2.0 * w * float(h[0]) / (w + float(h[0]))
    Dh_exit = 2.0 * w * float(h[-1]) / (w + float(h[-1]))
    if counterflow:
        L_ext_exit = ext_inlet_dh * Dh_exit
        L_ext_inj = ext_outlet_dh * Dh_inj
    else:
        L_ext_inj = ext_inlet_dh * Dh_inj
        L_ext_exit = ext_outlet_dh * Dh_exit

    dir_inj = bd.Vector(-1.0, 0.0, 0.0)
    dir_exit = bd.Vector(math.cos(theta_e), 0.0, math.sin(theta_e))

    ext_inj = bd.extrude(inj_face, amount=L_ext_inj, dir=dir_inj)
    ext_exit = bd.extrude(exit_face, amount=L_ext_exit, dir=dir_exit)

    fluid = fuse_keep_seams(fluid_core, ext_inj, ext_exit)

    # Cut full_wedge using the extended fluid body so there is no coplanar end-face degeneracy
    solid = full_wedge.cut(fluid)
    if isinstance(solid, bd.ShapeList):
        solid = solid[0]

    # Half-channel mode: cleanly slice both bodies at Y = 0 (keeping Y >= 0) with a plain box
    if half_sector:
        half_box = bd.Solid.make_box(
            (x_hi - x_lo) + 100.0,
            z_hi,
            z_hi + 100.0,
            bd.Plane((x_lo - 50.0, 0.0, -50.0)),
        )
        solid = intersect_keep_seams(solid, half_box)
        fluid = intersect_keep_seams(fluid, half_box)

    if not solid.is_valid:
        raise RuntimeError("Generated solid body is not B-rep valid!")
    if not fluid.is_valid:
        raise RuntimeError("Generated fluid body is not B-rep valid!")

    print(f"  Injector extension: {L_ext_inj:.2f} mm ({L_ext_inj/Dh_inj:.1f} x Dh={Dh_inj:.2f} mm) along -X")
    print(f"  Nozzle-exit ext:    {L_ext_exit:.2f} mm ({L_ext_exit/Dh_exit:.1f} x Dh={Dh_exit:.2f} mm) along {math.degrees(theta_e):.2f} deg")
    print(f"  solid: valid={solid.is_valid}, faces={len(solid.faces())}, vol={solid.volume:.1f} mm^3")
    print(f"  fluid: valid={fluid.is_valid}, faces={len(fluid.faces())}, vol={fluid.volume:.1f} mm^3")
    if half_sector:
        print("  NOTE (--half): Fluent mass-flow-inlet = m_dot_channel / 2 (velocity-inlet & gas-bc unchanged).")

    # ---------------- Classify every external face ----------------
    # Reference plane at nozzle exit: points past (x_wall[-1], z_wall[-1]) along dir_exit
    tx_e, tz_e = math.cos(theta_e), math.sin(theta_e)
    s_exit_ref = float(x_wall[-1]) * tx_e + float(z_wall[-1]) * tz_e

    # Symmetry wedge plane normals: (+/- cos(alpha), -/+ sin(alpha)) in YZ
    sym_n1 = np.array([0.0, math.cos(half_angle_rad), -math.sin(half_angle_rad)])
    sym_n2 = np.array([0.0, math.cos(half_angle_rad), math.sin(half_angle_rad)])

    tags: list[dict] = []
    solid_counts: dict[str, int] = {}
    solid_sym_tag = "symmetry_solid" if half_sector else "symmetry"

    # 1) Classify solid faces using exact plane equations (valid for any N)
    for f in solid.faces():
        c = f.center()
        r_c = math.hypot(c.Y, c.Z)
        n_vec = f.normal_at(f.position_at(0.5, 0.5))
        n_arr = np.array([n_vec.X, n_vec.Y, n_vec.Z])
        geom = f.geom_type
        is_y_plane = geom == bd.GeomType.PLANE and abs(n_arr[0]) < 1e-4 and abs(n_arr[2]) < 1e-5

        # Half mode: Y = 0 channel-centreline cut faces on solid (normal strictly along +/-Y)
        if half_sector and is_y_plane and abs(c.Y) < 0.05:
            tag = solid_sym_tag
        # Channel side walls: planar y = +/- w/2 (normal strictly along +/-Y, n_z == 0)
        elif is_y_plane and abs(abs(c.Y) - 0.5 * w) < 0.05:
            tag = "_channel_interface"
        # Symmetry wedge planes: pass through X-axis at +/- 180/N deg (exact plane distance + normal)
        elif geom == bd.GeomType.PLANE and (
            (abs(c.Y * sym_n1[1] + c.Z * sym_n1[2]) < 0.05 and abs(float(np.dot(n_arr, sym_n1))) > 0.9999)
            or (abs(c.Y * sym_n2[1] + c.Z * sym_n2[2]) < 0.05 and abs(float(np.dot(n_arr, sym_n2))) > 0.9999)
        ):
            tag = solid_sym_tag
        # Injector end face (x = 0)
        elif geom == bd.GeomType.PLANE and abs(n_arr[0]) > 0.999 and abs(c.X) < 0.05:
            tag = "solid_ends"
        # Nozzle-exit end face (small axial span near nozzle exit normal cut)
        elif (
            abs(c.X * tx_e + r_c * tz_e - s_exit_ref) < 0.5
            and (f.bounding_box().max.X - f.bounding_box().min.X) < end_span_lim
        ):
            tag = "solid_ends"
        else:
            # Revolved surface: compare distance from (c.X, r_c) to the 4 profile curves
            d_wall = point_curve_dist_xz(c.X, r_c, x_wall, z_wall)
            d_flr = point_curve_dist_xz(c.X, r_c, x_flr, z_flr)
            d_top = point_curve_dist_xz(c.X, r_c, x_top, z_top)
            d_out = point_curve_dist_xz(c.X, r_c, x_out, z_out)
            best_d, best_k = min(
                (d_wall, "hot_wall"),
                (d_flr, "_channel_interface"),
                (d_top, "_channel_interface"),
                (d_out, "jacket_wall"),
            )
            if best_d > 0.5:
                raise RuntimeError(
                    f"Unclassified solid face at c=({c.X:.2f},{c.Y:.2f},{c.Z:.2f}), "
                    f"geom={geom}, min_dist={best_d:.3f} mm"
                )
            tag = best_k

        solid_counts[tag] = solid_counts.get(tag, 0) + 1
        if not tag.startswith("_"):
            tags.append(face_bbox_entry("solid", f, tag))

    # 2) Classify fluid faces
    fluid_counts: dict[str, int] = {}
    inj_cap_name = "coolant_outlet" if counterflow else "coolant_inlet"
    exit_cap_name = "coolant_inlet" if counterflow else "coolant_outlet"

    for f in fluid.faces():
        c = f.center()
        r_c = math.hypot(c.Y, c.Z)
        s_exit_c = c.X * tx_e + r_c * tz_e
        n_vec = f.normal_at(f.position_at(0.5, 0.5))
        n_arr = np.array([n_vec.X, n_vec.Y, n_vec.Z])
        is_y_plane = f.geom_type == bd.GeomType.PLANE and abs(n_arr[0]) < 1e-4 and abs(n_arr[2]) < 1e-5

        # Half mode: Y = 0 channel & extension centreline faces -> symmetry_fluid (NOT wall!)
        if half_sector and is_y_plane and abs(c.Y) < 0.05:
            tag = "symmetry_fluid"
        # Check end caps of extensions
        elif abs(c.X - (-L_ext_inj)) < 0.2:
            tag = inj_cap_name
        elif abs(s_exit_c - (s_exit_ref + L_ext_exit)) < 0.5:
            tag = exit_cap_name
        # Faces strictly outside the solid (in either extension) -> extension_walls
        elif c.X < -0.1 or s_exit_c > s_exit_ref + 0.1:
            tag = "extension_walls"
        else:
            # Inside the solid channel -> shared solid-fluid interface
            tag = "_channel_interface"

        fluid_counts[tag] = fluid_counts.get(tag, 0) + 1
        if not tag.startswith("_"):
            tags.append(face_bbox_entry("fluid", f, tag))

    print("  solid face breakdown:", solid_counts)
    print("  fluid face breakdown:", fluid_counts)

    # Strict face-count sanity checks so misclassified / dropped faces never pass silently
    expected_solid = {
        "hot_wall": 1,
        "jacket_wall": 1,
        "solid_ends": 2,
        solid_sym_tag: 3 if half_sector else 2,
        "_channel_interface": 3 if half_sector else 4,
    }
    if solid_counts != expected_solid:
        raise RuntimeError(
            f"Unexpected solid face breakdown: got {solid_counts}, expected {expected_solid}"
        )
    expected_iface_each = 3 if half_sector else 4
    if fluid_counts.get("coolant_inlet") != 1 or fluid_counts.get("coolant_outlet") != 1:
        raise RuntimeError(f"Expected 1 coolant_inlet and 1 coolant_outlet face, got {fluid_counts}")
    if fluid_counts.get("_channel_interface") != expected_iface_each:
        raise RuntimeError(
            f"Expected {expected_iface_each} fluid interface faces, got {fluid_counts}"
        )
    if fluid_counts.get("extension_walls") != (6 if half_sector else 8):
        raise RuntimeError(f"Unexpected fluid extension_walls count: {fluid_counts}")
    if half_sector and fluid_counts.get("symmetry_fluid", 0) < 1:
        raise RuntimeError(f"Missing symmetry_fluid face(s): {fluid_counts}")

    # Export clean 2-body assembly STEP
    solid.label = "solid"
    fluid.label = "fluid"
    assembly = bd.Compound(children=[solid, fluid], label="regen_sector_half" if half_sector else "regen_sector")

    step_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    dsco_path.parent.mkdir(parents=True, exist_ok=True)
    bd.export_step(assembly, step_path, unit=bd.Unit.MM)

    expected_interface_faces = solid_counts["_channel_interface"] + fluid_counts["_channel_interface"]
    manifest = {
        "step_file": str(step_path),
        "dsco_file": str(dsco_path),
        "log_file": str(step_path.with_suffix(".discovery.log")),
        "bodies": ["solid", "fluid"],
        "expected_interface_faces": expected_interface_faces,
        "meta": {
            "half_sector": half_sector,
            "N_channels": N,
            "w_mm": w,
            "t_w_mm": t_w,
            "t_jacket_mm": t_jacket,
            "counterflow": counterflow,
            "ext_inlet_dh": ext_inlet_dh,
            "ext_outlet_dh": ext_outlet_dh,
            "L_ext_inj_mm": L_ext_inj,
            "L_ext_exit_mm": L_ext_exit,
            "exit_angle_deg": math.degrees(theta_e),
        },
        "faces": tags,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"Wrote {step_path}")
    print(f"Wrote {manifest_path} ({len(tags)} tagged boundary faces)")
    return manifest


def run_discovery(
    step_path: pathlib.Path,
    manifest_path: pathlib.Path,
    discovery_exe: pathlib.Path | None = None,
    timeout_s: int = 180,
) -> None:
    exe = find_discovery_exe(discovery_exe)
    cmd = [
        str(exe),
        "--hidden",
        "--open",
        str(step_path),
        "--run-script",
        str(DISCOVERY_SCRIPT),
        "--exit-after-script",
    ]
    print(f"Launching headless ANSYS Discovery ({exe})...", flush=True)
    env = dict(
        **os.environ,
        REGEN_CAD_MANIFEST=str(manifest_path),
        # Suppress ANSYS's modal "license will expire in <=14 days" popup in headless mode
        ANS_FLEXLM_EXPWARN_DAYS="7",
    )
    try:
        res = subprocess.run(
            cmd,
            env=env,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            close_fds=True,
            timeout=timeout_s,
            check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(
            f"ANSYS Discovery timed out after {timeout_s} s (check ANSYS license / Purdue VPN, "
            f"or inspect {step_path.with_suffix('.discovery.log')})."
        ) from exc
    if res.returncode != 0:
        raise RuntimeError(
            f"Discovery exited with code {res.returncode}. "
            f"Check {step_path.with_suffix('.discovery.log')}"
        )
    print("Discovery finished cleanly (exit code 0).", flush=True)


def main() -> None:
    p = argparse.ArgumentParser(description="Build 1-channel or half-channel regen CHT sector (.step + .dsco).")
    p.add_argument("--csv", type=pathlib.Path, default=DEFAULT_CSV)
    p.add_argument("--yaml", type=pathlib.Path, default=DEFAULT_YAML)
    p.add_argument("--half", action="store_true", help="Build half-channel sector (Y >= 0, cuts mesh cells in half)")
    p.add_argument("--step", type=pathlib.Path, default=None)
    p.add_argument("--dsco", type=pathlib.Path, default=None)
    p.add_argument("--manifest", type=pathlib.Path, default=None)
    p.add_argument("--inlet-dh", type=float, default=10.0, help="Inlet extension length in Dh")
    p.add_argument("--outlet-dh", type=float, default=8.0, help="Outlet extension length in Dh")
    p.add_argument("--discovery-exe", type=pathlib.Path, default=None, help="Path to ANSYS Discovery.exe")
    p.add_argument("--no-discovery", action="store_true", help="Only build STEP + JSON manifest")
    args = p.parse_args()

    suffix = "_half" if args.half else ""
    step_path = args.step or (TMP_DIR / f"regen_sector{suffix}.step")
    dsco_path = args.dsco or (ROOT / "output" / f"regen_sector{suffix}.dsco")
    manifest_path = args.manifest or (TMP_DIR / f"regen_face_tags{suffix}.json")

    build_sector(
        csv_path=args.csv,
        yaml_path=args.yaml,
        step_path=step_path,
        manifest_path=manifest_path,
        dsco_path=dsco_path,
        ext_inlet_dh=args.inlet_dh,
        ext_outlet_dh=args.outlet_dh,
        half_sector=args.half,
    )
    if not args.no_discovery:
        run_discovery(step_path, manifest_path, discovery_exe=args.discovery_exe)


if __name__ == "__main__":
    main()
