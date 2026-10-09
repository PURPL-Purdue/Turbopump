"""
This script generates cad for the rotor and stator
Author: Amanjyoti Mridha


i made two options for blade generation:
- constant: the profile is directly extruded along the blade's length
- wrap: the profile is wrapped around the cylindrical hub surface so locally the wall
is normal to the surface

Because cadquery's union thing is a little slow, I also gave an option
to export without joining
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import *
import numpy as np
import cadquery as cq

@dataclass
class BladeDiskConfig:
    """
    i use this to control how blade geometry is generated
    """
    x_upper: np.ndarray
    y_upper: np.ndarray
    x_lower: np.ndarray
    y_lower: np.ndarray

    r_m: float
    r_hub: float
    r_tip: float
    r_disk: float # this is inner radius of the ring, this is what hub would fuse to

    num_blades: int
    method: Literal["wrap", "constant"] = "wrap"
    at_specified_points: bool = False
    specified_points: Optional[np.ndarray] = None

    hub_width_factor: float = 1.05
    fuse_blades_to_hub: bool = True

    n_section_points: int = 120 # points per surface after resampling
    point_tol: float = 1e-6 # coincident-point tolerance (same units as geometry)
    root_embed: Optional[float] = None # how far below r_hub the blade root starts (default: 50% of hub wall thickness)

    # step file written in mm for cadquery so for m-mm
    # stl file has native units
    step_scale: float = 1000.0

    output_path: str = "bladed_disk.step"
    also_export_stl: bool = False
    stl_path: Optional[str] = None

"""
helpers for CAD generation
"""
def remove_duplicate_and_resample(x, y, n=120, tol=1e-6):
    """
    Drop coincident points, then resample uniformly by arc length.
    tol: i use this to determine if points are coincident
    n: number of points to resample to
    """
    x = np.asarray(x, float); y = np.asarray(y, float)
    keep = np.r_[True, np.hypot(np.diff(x), np.diff(y)) > tol]
    x, y = x[keep], y[keep]
    s = np.r_[0.0, np.cumsum(np.hypot(np.diff(x), np.diff(y)))] # calc curve length
    si = np.linspace(0.0, s[-1], n) # s[-1] is curve len, resample n pts
    return np.interp(si, s, x), np.interp(si, s, y) # interpolate to new points


def clean_and_close_section(x_upper, y_upper, x_lower, y_lower):
    """
    close the blade section by finding a point between upper and lower surfaces
    for LE and TE and connecting them (ensure closed shape)
    """
    x_upper = np.asarray(x_upper, float).copy(); y_upper = np.asarray(y_upper, float).copy()
    x_lower = np.asarray(x_lower, float).copy(); y_lower = np.asarray(y_lower, float).copy()

    # add check to mak sure they are same len
    if len(x_upper) != len(y_upper) or len(x_lower) != len(y_lower):
        raise ValueError("x/y arrays must be paired and same length")
    if len(x_upper) < 2 or len(x_lower) < 2:
        raise ValueError("Need at least 2 points per surface")

    # i get an avg point for TE and LE (not necessarily physical LE and TE but based on what is in the arras)
    # then replace the first and last point
    le = np.array([(x_upper[0] + x_lower[0]) / 2, (y_upper[0] + y_lower[0]) / 2])
    te = np.array([(x_upper[-1] + x_lower[-1]) / 2, (y_upper[-1] + y_lower[-1]) / 2])
    x_upper[0], y_upper[0] = le; x_lower[0], y_lower[0] = le
    x_upper[-1], y_upper[-1] = te; x_lower[-1], y_lower[-1] = te
    return x_upper, y_upper, x_lower, y_lower, le, te


def blade_project_3D(x_upper, y_upper, x_lower, y_lower, r, r_m, method):
    """
    helper to convert blade profile to 3D coordinates
    I do this assuming profile is 2D in the mean radius plane,
    then I either do:
    1. wrap: 
        x coord is axial in 2D mapped to z axis (axial dir), y cord is mapped to radial dir (x y pos)
        assume 0 is at theta = 0 so get lower and upper angles at every y coord from y_upper/r_m and y_lower/r_m
        find 3D x and y coordinates at the specified radius using r*cos(theta) = x, r*sin(theta) = y
    2. constant: 
        x coord is axial in 2D mapped to z axis (axial dir), y cord is mapped to radial dir (x y pos)
        all points are at the same radius so I just shift the x coordinate by setting it all to the 
        desire radius, y coordinate is the blade y profile
    """
    if method == "wrap":
        tu, tl = y_upper / r_m, y_lower / r_m # angles
        return ((r * np.cos(tu), r * np.sin(tu), x_upper),
                (r * np.cos(tl), r * np.sin(tl), x_lower))
    if method == "constant":
        return ((np.full_like(x_upper, r), y_upper, x_upper),
                (np.full_like(x_lower, r), y_lower, x_lower))
    raise ValueError(f"Unknown method '{method}', expected 'wrap' or 'constant'")


def point_arrays_to_wire(upper_xyz, lower_xyz) -> "cq.Wire":
    """
    I convert the arrays for 3D coords to a closed CQ wire.
    """
    up = [cq.Vector(float(x), float(y), float(z)) for x, y, z in zip(*upper_xyz)]
    lo = [cq.Vector(float(x), float(y), float(z)) for x, y, z in zip(*lower_xyz)]
    lo[0], lo[-1] = up[0], up[-1] # i make sure the wire is closed
    loop = cq.Wire.assembleEdges([cq.Edge.makeSpline(up), cq.Edge.makeSpline(list(reversed(lo)))])
    return loop


def pitch_check(y_upper, y_lower, r_m, r_hub, num_blades):
    """
    as a check, I see how the pitch compares to the blade thickness (not the physical
    max thickness but more how far the y extent of the 2d profie is)
    if pitch < max "height" then there is a chance of intersection, tho for
    my rotor blades this is not a major concern since the blades are made to not intersect
    and the height is small
    """
    y_all = np.concatenate([y_upper, y_lower])
    theta_span = (y_all.max() - y_all.min()) / r_m
    pitch = 2.0 * np.pi / num_blades
    if theta_span > 0.95 * pitch:
        warnings.warn(
            f"Blade angular extent (~{np.degrees(theta_span):.1f} deg) is close to or exceeds "
            f"the blade pitch (~{np.degrees(pitch):.1f} deg). Adjacent blades may intersect.",
            stacklevel=2) # i give warning but imma proceed anyways 


"""
build solid
"""

def build_hub(r_disk, r_hub, width, z_center) -> "cq.Shape":
    """
    Extrude hub on offset XY plane (i set z as axial dir)
    get xy plane -> offset in z by width/2 -> draw circle r_hub and r_disk -> extrude ring
    """
    if r_disk >= r_hub:
        raise ValueError("r_disk must be smaller than r_hub")
    return (cq.Workplane("XY").workplane(offset=z_center - width / 2.0)
            .circle(r_hub).circle(r_disk).extrude(width)).val()


def build_blade_solid(x_u, y_u, x_l, y_l, r_m, r_root, r_tip, method, z_lo, z_hi) -> "cq.Shape":
    """
    Blade from r_root (buried inside the hub) out to r_tip
    1. constant:
        i to make sure blade is inside hub (no floating) I use trig so I get the max y offset
        from the direct radial dir to get the max distance I have to extrude (before cut) to reach
        r_tip
        then i do a linear extrusion from root to this end radius
        i then sketch another ring and extrude it to create the cut ring (extrude a bit behind and after in z)
        then using intersect to cut away the ring from the blade thus giving a round outer profile 
    2. wrap:
        I first find the projection of the 2D blade profile wrapped around a cylinder at the blade root and tip
        this gives upper and lower curves that I make into splines
        then I make a ruled surface between them (a ruled surface is a surface that is 
        generated by moving a straight line in space) which creates the radial side profiles of the blade
        then I also make the top and bottom caps using makeNSidedSurface
        this creates a series of faces -> shell -> solid blade
    """
    if method == "constant":
        y_abs = max(np.abs(y_u).max(), np.abs(y_l).max())
        r_end = float(np.hypot(r_tip, y_abs)) + 1e-4     # overshoot, trimmed below
        face = cq.Face.makeFromWires(
            point_arrays_to_wire(*blade_project_3D(x_u, y_u, x_l, y_l, r_root, r_m, method)))
        blade = cq.Solid.extrudeLinear(face, cq.Vector(r_end - r_root, 0, 0))
        # trim tip to the cylinder r = r_tip
        pad = 0.5 * (z_hi - z_lo) + 1e-3
        cyl = (cq.Workplane("XY").workplane(offset=z_lo - pad)
               .circle(r_tip).extrude(z_hi - z_lo + 2 * pad)).val()
        return blade.intersect(cyl)

    # theta is fixed along the span ((x_u,y_u)_i and (x_l,y_l)_i lie on same radial line), so every 
    # rib is a straight radial line and a ruled surface between the root and tip curves makes the blade
    def _edges(r):
        (Xu, Yu, Zu), (Xl, Yl, Zl) = blade_project_3D(x_u, y_u, x_l, y_l, float(r), r_m, method)
        up = [cq.Vector(float(a), float(b), float(c)) for a, b, c in zip(Xu, Yu, Zu)]
        lo = [cq.Vector(float(a), float(b), float(c)) for a, b, c in zip(Xl, Yl, Zl)]
        lo[0], lo[-1] = up[0], up[-1]
        return cq.Edge.makeSpline(up), cq.Edge.makeSpline(lo)

    ua, la = _edges(r_root)
    ub, lb = _edges(r_tip)
    faces = [cq.Face.makeRuledSurface(ua, ub), cq.Face.makeRuledSurface(la, lb),
             cq.Face.makeNSidedSurface([ua, la], []), cq.Face.makeNSidedSurface([ub, lb], [])]
    return cq.Solid.makeSolid(cq.Shell.makeShell(faces)).fix()


def pattern_and_combine(hub, blade, num_blades, fuse, at_specified_points=False, specified_points=None) -> "cq.Shape":
    """
    I create a pattern of the blade around the hub (or at specified points) and
    if fuse i combine them into a single solid

    i add the specific points option because our stator has varying blade geometries at various positions
    i add fuse as a param because cadquery fuse is slow :/ 
    """
    def rot(shape, angle):
        return shape.rotate(cq.Vector(0, 0, 0), cq.Vector(0, 0, 1), angle)

    def rot_uniform(shape, k):
        return rot(shape, k * 360.0 / num_blades)

    if fuse:
        if at_specified_points and specified_points is not None:
            blades = [rot(blade, angle) for angle in specified_points]
        else:
            blades = [rot_uniform(blade, k) for k in range(num_blades)]
        return hub.fuse(*blades).clean()

    # un-fused: remove the buried root so each blade starts exactly on the hub OD
    blade_out = blade.cut(hub)
    if at_specified_points and specified_points is not None:
        return cq.Compound.makeCompound([hub] + [rot(blade_out, angle) for angle in specified_points])
    else:
        return cq.Compound.makeCompound([hub] + [rot_uniform(blade_out, k) for k in range(num_blades)])


"""
generation function 
"""
def generate_bladed_disk(cfg: BladeDiskConfig) -> "cq.Workplane":
    """
    This is the main function to generate teh blade disk based on the provided configuration
    works as follows:
    1. remove duplicate points and resample the upper and lower surface data
    2. clean and close the section
    3. build the hub
    4. build the blade
    5. pattern and combine the blades with the hub
    """
    xu, yu = remove_duplicate_and_resample(cfg.x_upper, cfg.y_upper, cfg.n_section_points, cfg.point_tol)
    xl, yl = remove_duplicate_and_resample(cfg.x_lower, cfg.y_lower, cfg.n_section_points, cfg.point_tol)
    x_u, y_u, x_l, y_l, le, te = clean_and_close_section(xu, yu, xl, yl)

    # chord = float(np.hypot(te[0] - le[0], te[1] - le[1]))
    # I use axial chord rather than actual chord
    chord = max(np.max(x_u), np.max(x_l)) - min(np.min(x_u), np.min(x_l))
    if chord <= 0:
        raise ValueError("Computed chord length is zero -- check LE/TE points")
    if cfg.r_tip <= cfg.r_hub:
        raise ValueError("r_tip must be greater than r_hub")

    hub_width = cfg.hub_width_factor * chord
    z_center = (le[0] + te[0]) / 2.0
    pitch_check(y_u, y_l, cfg.r_m, cfg.r_hub, cfg.num_blades)

    # embedded root radius
    embed = cfg.root_embed if cfg.root_embed is not None else 0.5 * (cfg.r_hub - cfg.r_disk)
    r_root = cfg.r_hub - embed
    y_abs = max(np.abs(y_u).max(), np.abs(y_l).max())
    if cfg.method == "constant":
        corner = float(np.hypot(r_root, y_abs))
        if corner >= cfg.r_hub:
            raise ValueError(f"root_embed too small: blade root corner (r={corner:.5f}) pokes out "
                             f"of the hub OD ({cfg.r_hub}) -> increase root_embed")
        if r_root <= cfg.r_disk:
            raise ValueError("root_embed too large: blade root reaches the bore")

    hub = build_hub(cfg.r_disk, cfg.r_hub, hub_width, z_center)
    blade = build_blade_solid(x_u, y_u, x_l, y_l, cfg.r_m, r_root, cfg.r_tip, cfg.method,
                               z_center - hub_width / 2, z_center + hub_width / 2)
    if not blade.isValid():
        raise RuntimeError("blade solid is invalid -> check the section data")

    shape = pattern_and_combine(hub, blade, cfg.num_blades, cfg.fuse_blades_to_hub, cfg.at_specified_points, cfg.specified_points)
    if not shape.isValid():
        warnings.warn("Final shape failed OpenCascade validity check")
    assembly = cq.Workplane(obj=shape)

    # cadquery does step in mm so i have to scale
    step_shape = shape.scale(cfg.step_scale) if cfg.step_scale != 1.0 else shape
    cq.exporters.export(cq.Workplane(obj=step_shape), cfg.output_path)
    print(f"Wrote {cfg.output_path}  (chord={chord:.4f}, hub_width={hub_width:.4f}, "
          f"method='{cfg.method}', fused={cfg.fuse_blades_to_hub}, "
          f"solids={len(shape.Solids())}, valid={shape.isValid()})")

    if cfg.also_export_stl:
        stl_path = cfg.stl_path or (cfg.output_path.rsplit(".", 1)[0] + ".stl")
        # tolerance in model units -> make finer than default so the hub OD looks round
        cq.exporters.export(assembly, stl_path, tolerance=1e-5, angularTolerance=0.05)
        print(f"Wrote {stl_path}")
    return assembly


"""
Flow Domain Generation
"""

@dataclass
class FlowDomainConfig:
    blisk: BladeDiskConfig                      # same config you use for the blisk
 
    # axial extension of the annulus past the blisk hub faces (same units as geometry)
    inlet_extension: float = 0.0
    outlet_extension: float = 0.0
    # radial extension of the outer wall above r_tip (tip leakage gap), 0 = outer wall at r_tip
    tip_extension: float = 0.0
 
    # passage selection (non-periodic).
    # If blisk.at_specified_points: len(map) == len(specified_points), map[k]=1 builds the passage
    # between point k and point k+1 (last one wraps to first). None -> all passages.
    # Otherwise map (if given) applies to the uniformly spaced blades, len == num_blades.
    passage_map: Optional[Sequence[int]] = None
 
    # periodic sector (uniform blisks only): number of blades m in the sector (must divide num_blades).
    # None -> not periodic (use passages as above).
    periodic_blades: Optional[int] = None
    # angle (deg) of the first blade in the sector; the sector is the blades at
    # start + k*pitch, k = 0..m-1, bounded by mid-passage faces. Default 0 (blade at theta=0, same as blisk).
    periodic_start_deg: float = 0.0
    # number of axial stations used to follow the passage with the periodic faces (more = smoother, slower)
    n_periodic_stations: int = 60
    # number of radial stations used for the periodic faces with method="constant"
    n_periodic_radial: int = 7
 
    # combine all sectors/passages into a single solid (boolean fuse, can be slow).
    # False -> returned as a compound of separate solids.
    fuse_sectors: bool = False
 
    output_path: str = "flow_domain.step"
    also_export_stl: bool = False
    stl_path: Optional[str] = None
    step_scale: Optional[float] = None          # None -> use blisk.step_scale
 
 
"""
helpers for flow domain generation
"""
def prepare_blisk_geometry(cfg: BladeDiskConfig, r_tip_build: Optional[float] = None):
    """
    Repeats the preprocessing of generate_bladed_disk (resample, close, sizing) and builds one
    blade solid at angle 0. r_tip_build lets the blade be built slightly longer than r_tip
    so the cutting tool never has a face coincident with the flow domain outer wall.
    Returns blade, hub_width, z_center, chord, (x_u, y_u, x_l, y_l)
    """
    xu, yu = remove_duplicate_and_resample(cfg.x_upper, cfg.y_upper, cfg.n_section_points, cfg.point_tol)
    xl, yl = remove_duplicate_and_resample(cfg.x_lower, cfg.y_lower, cfg.n_section_points, cfg.point_tol)
    x_u, y_u, x_l, y_l, le, te = clean_and_close_section(xu, yu, xl, yl)
 
    chord = max(np.max(x_u), np.max(x_l)) - min(np.min(x_u), np.min(x_l))
    if chord <= 0:
        raise ValueError("Computed chord length is zero -- check LE/TE points")
    if cfg.r_tip <= cfg.r_hub:
        raise ValueError("r_tip must be greater than r_hub")
 
    hub_width = cfg.hub_width_factor * chord
    z_center = (le[0] + te[0]) / 2.0
    pitch_check(y_u, y_l, cfg.r_m, cfg.r_hub, cfg.num_blades)
 
    embed = cfg.root_embed if cfg.root_embed is not None else 0.5 * (cfg.r_hub - cfg.r_disk)
    r_root = cfg.r_hub - embed
    r_tip_b = cfg.r_tip if r_tip_build is None else r_tip_build
 
    blade = build_blade_solid(x_u, y_u, x_l, y_l, cfg.r_m, r_root, r_tip_b, cfg.method,
                              z_center - hub_width / 2, z_center + hub_width / 2)
    if not blade.isValid():
        raise RuntimeError("blade solid is invalid -> check the section data")
    return blade, hub_width, z_center, chord, (x_u, y_u, x_l, y_l)
 
 
def build_flow_ring(r_in, r_out, z_lo, z_hi) -> "cq.Shape":
    """
    Full annular volume between r_in and r_out from z_lo to z_hi
    """
    if r_out <= r_in:
        raise ValueError("outer flow radius must be greater than hub radius")
    return (cq.Workplane("XY").workplane(offset=z_lo)
            .circle(r_out).circle(r_in).extrude(z_hi - z_lo)).val()
 
 
def build_pie_slice(start_deg, span_deg, r_out, z_lo, z_hi) -> "cq.Shape":
    """
    Straight pie slice (wedge) solid from start_deg to start_deg+span_deg, radius comfortably larger
    than r_out so it can be intersected with the annulus. Used for the individual passages.
    """
    R = 2.0 * r_out
    a0 = np.radians(start_deg)
    a1 = np.radians(start_deg + span_deg)
    am = 0.5 * (a0 + a1)
    return (cq.Workplane("XY").workplane(offset=z_lo)
            .moveTo(0, 0)
            .lineTo(R * np.cos(a0), R * np.sin(a0))
            .threePointArc((R * np.cos(am), R * np.sin(am)), (R * np.cos(a1), R * np.sin(a1)))
            .close().extrude(z_hi - z_lo)).val()
 
 
def build_periodic_sector_tool(x_u, y_u, x_l, y_l, r_m, method, num_blades, m, first_blade_deg,
                               r_lo, r_hi, z_lo, z_hi, n_stations=60, n_radial=7) -> "cq.Shape":
    """
    Solid whose two side faces follow the blade passage (periodic faces), to be intersected with
    the flow annulus.
 
    1. camber line = index-paired midpoint of upper and lower surfaces (z, theta) at each radius
       (wrap: theta = y/r_m, constant: theta = asin(y/r))
    2. periodic face 1 = camber - pitch/2  (mid-passage between the blade before the first one and
       the first one); periodic face 2 = face 1 rotated by m*pitch. Blades first..first+m-1 sit between
    3. at a set of axial stations (z), a planar cross-section is built: annular sector at that z
       bounded by the two periodic curves, inner arc (r_lo) and outer arc (r_hi); upstream of the first
       and downstream of the last camber point the cut is held at constant theta
    4. ruled loft through all sections gives the solid (r_lo/r_hi overshoot the real annulus so the
       exact cylinders come from the later intersect with the ring)
    """
    n = len(x_u)
    idx = np.unique(np.linspace(0, n - 1, min(n_stations, n)).astype(int))
    xu, yu, xl, yl = x_u[idx], y_u[idx], x_l[idx], y_l[idx]
    z = 0.5 * (xu + xl)
    dz = np.diff(z)
    if np.all(dz > 0):
        pass
    elif np.all(dz < 0):
        xu, yu, xl, yl, z = xu[::-1], yu[::-1], xl[::-1], yl[::-1], z[::-1]
    else:
        raise ValueError("camber line z is not monotonic -> blade-following periodic faces are not "
                         "supported for this section (z must increase or decrease from LE to TE)")
 
    pitch = 2.0 * np.pi / num_blades
    span = m * pitch
    start = np.radians(first_blade_deg)
 
    def theta_cam(r):
        if method == "wrap":
            tu, tl = yu / r_m, yl / r_m
        else:
            tu, tl = np.arcsin(np.clip(yu / r, -1, 1)), np.arcsin(np.clip(yl / r, -1, 1))
        return 0.5 * (tu + tl) - 0.5 * pitch + start
 
    radii = [r_lo, r_hi] if method == "wrap" else list(np.linspace(r_lo, r_hi, max(n_radial, 3)))
    cam = {r: theta_cam(r) for r in radii}
 
    pad = 0.05 * (z_hi - z_lo)
    z_first, z_last = z[0], z[-1]
    if z_first <= z_lo - pad or z_last >= z_hi + pad:
        raise ValueError("blade camber extends beyond the flow domain axial range")
    zs = np.r_[z_lo - pad, z, z_hi + pad]
 
    def P(r, t, zv):
        return cq.Vector(float(r * np.cos(t)), float(r * np.sin(t)), float(zv))
 
    def section(i):
        j = min(max(i - 1, 0), len(z) - 1)
        zv = zs[i]
        ta_lo, ta_hi = cam[r_lo][j], cam[r_hi][j]
        inner = cq.Edge.makeThreePointArc(P(r_lo, ta_lo, zv), P(r_lo, ta_lo + span / 2, zv),
                                          P(r_lo, ta_lo + span, zv))
        outer = cq.Edge.makeThreePointArc(P(r_hi, ta_hi, zv), P(r_hi, ta_hi + span / 2, zv),
                                          P(r_hi, ta_hi + span, zv))
        if method == "wrap":
            side_a = cq.Edge.makeLine(P(r_lo, ta_lo, zv), P(r_hi, ta_hi, zv))
            side_b = cq.Edge.makeLine(P(r_lo, ta_lo + span, zv), P(r_hi, ta_hi + span, zv))
        else:
            side_a = cq.Edge.makeSpline([P(r, cam[r][j], zv) for r in radii])
            side_b = cq.Edge.makeSpline([P(r, cam[r][j] + span, zv) for r in radii])
        return cq.Wire.assembleEdges([inner, side_b, outer, side_a])
 
    wires = [section(i) for i in range(len(zs))]
    return cq.Solid.makeLoft(wires, True)
 
 
def resolve_flow_regions(fcfg: FlowDomainConfig):
    """
    Decide which angular regions to build and which blades bound each one.
    Returns list of (start_deg, span_deg, [blade_angles_deg], is_periodic)
    span 360 = full ring (no cut needed)
    """
    cfg = fcfg.blisk
    N = cfg.num_blades
 
    # periodic sector
    if fcfg.periodic_blades is not None:
        if cfg.at_specified_points:
            raise ValueError("periodic sector only valid for a blisk with the full uniform blade count "
                             "(at_specified_points must be False)")
        m = int(fcfg.periodic_blades)
        if m < 1 or N % m != 0:
            raise ValueError(f"periodic_blades ({m}) must be a factor of num_blades ({N})")
        pitch = 360.0 / N
        s0 = float(fcfg.periodic_start_deg)
        blades = [s0 + k * pitch for k in range(m)]
        if m == N:
            return [(0.0, 360.0, blades, False)]
        return [(s0, m * pitch, blades, True)]
 
    # individual passages between consecutive blades
    if cfg.at_specified_points and cfg.specified_points is not None:
        pts = [float(p) for p in cfg.specified_points]
    else:
        pts = [k * 360.0 / N for k in range(N)]
    n = len(pts)
    pmap = list(fcfg.passage_map) if fcfg.passage_map is not None else [1] * n
    if len(pmap) != n:
        raise ValueError(f"passage_map length ({len(pmap)}) must equal number of blade points ({n})")
 
    regions = []
    for k in range(n):
        if not pmap[k]:
            continue
        a, b = pts[k], pts[(k + 1) % n]
        span = (b - a) % 360.0
        if span < 1e-9:  # single blade (or coincident points) -> whole ring
            regions.append((a, 360.0, [a], False))
        else:
            regions.append((a, span, [a, b], False))
    if not regions:
        raise ValueError("passage_map selects no passages")
    return regions
 
 
"""
generation function
"""
def generate_flow_domain(fcfg: FlowDomainConfig) -> "cq.Workplane":
    """
    Generate the flow domain through a blisk, similar in usage to generate_bladed_disk.
    1. build blade solid (slightly overlong if tip_extension == 0 to avoid coincident faces)
    2. build annulus r_hub -> r_tip + tip_extension, z extended by inlet/outlet extensions
    3. work out regions (passages from the map, or periodic sector)
    4. per region: intersect annulus with a pie slice (passages) or the blade-following periodic
       tool (periodic sector), then cut the bounding blade(s)
    5. optionally fuse all sectors, export (STEP scaled like the blisk, optional STL)
    """
    cfg = fcfg.blisk
    if min(fcfg.inlet_extension, fcfg.outlet_extension, fcfg.tip_extension) < 0:
        raise ValueError("extensions must be >= 0")
 
    r_out = cfg.r_tip + fcfg.tip_extension
    # with no tip gap the blade tip would sit exactly on the outer wall -> overshoot the cutter
    r_tip_build = cfg.r_tip if fcfg.tip_extension > 0 else cfg.r_tip + 0.01 * (cfg.r_tip - cfg.r_hub)
 
    blade, hub_width, z_center, chord, (x_u, y_u, x_l, y_l) = prepare_blisk_geometry(cfg, r_tip_build)
 
    z_lo = z_center - hub_width / 2.0 - fcfg.inlet_extension
    z_hi = z_center + hub_width / 2.0 + fcfg.outlet_extension
 
    ring = build_flow_ring(cfg.r_hub, r_out, z_lo, z_hi)
 
    def rot(shape, angle):
        return shape.rotate(cq.Vector(0, 0, 0), cq.Vector(0, 0, 1), angle)
 
    regions = resolve_flow_regions(fcfg)
    pieces = []
    for start, span, blade_angles, periodic in regions:
        if span >= 360.0 - 1e-9:
            sector = ring
        elif periodic:
            pad_r = 0.1 * (r_out - cfg.r_hub)
            tool = build_periodic_sector_tool(
                x_u, y_u, x_l, y_l, cfg.r_m, cfg.method, cfg.num_blades, int(fcfg.periodic_blades),
                start, cfg.r_hub - pad_r, r_out + pad_r, z_lo, z_hi,
                n_stations=fcfg.n_periodic_stations, n_radial=fcfg.n_periodic_radial)
            sector = ring.intersect(tool)
        else:
            sector = ring.intersect(build_pie_slice(start, span, r_out, z_lo, z_hi))
        cutters = [rot(blade, a) for a in blade_angles]
        dom = sector.cut(*cutters).clean()
        pieces.extend(dom.Solids())
 
    if len(pieces) == 1:
        shape = pieces[0]
    elif fcfg.fuse_sectors:
        shape = pieces[0].fuse(*pieces[1:]).clean()
    else:
        shape = cq.Compound.makeCompound(pieces)
 
    if not shape.isValid():
        warnings.warn("Flow domain failed OpenCascade validity check")
    assembly = cq.Workplane(obj=shape)
 
    scale = fcfg.step_scale if fcfg.step_scale is not None else cfg.step_scale
    step_shape = shape.scale(scale) if scale != 1.0 else shape
    cq.exporters.export(cq.Workplane(obj=step_shape), fcfg.output_path)
    print(f"Wrote {fcfg.output_path}  (regions={len(regions)}, solids={len(shape.Solids())}, "
          f"fused={fcfg.fuse_sectors}, z=[{z_lo:.4f}, {z_hi:.4f}], "
          f"r=[{cfg.r_hub:.4f}, {r_out:.4f}], valid={shape.isValid()})")
 
    if fcfg.also_export_stl:
        stl_path = fcfg.stl_path or (fcfg.output_path.rsplit(".", 1)[0] + ".stl")
        cq.exporters.export(assembly, stl_path, tolerance=1e-5, angularTolerance=0.05)
        print(f"Wrote {stl_path}")
    return assembly
 
