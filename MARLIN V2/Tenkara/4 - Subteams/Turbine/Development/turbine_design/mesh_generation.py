"""
This program genereates the 2D cfd mesh for a blade row
I wanted to make it so I could specify the blade profile (x,y), inlet len, outlet len,
then create a midprofile from the mean y coordinate between the upper and lower surfaces of 
adjacent blades, then put N full blades in the mesh and set the upper and lower curves to be the 
midprofile (of the passage) which I could then use to set as upper and lower periodic boundaries
then the inlet wall and outlet wall are specified, and finally I wanted to add inflation layers
around the blades + refinement near the blades

I wanted to use gmsh because it has a good python API and powerful cad/mesh kernel 

Authors: Amanjyoti Mridha and a lot of Claude/ChatGPT lol
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from typing import Sequence

import numpy as np


# =========================================================================
# 1) Pure-Python / numpy geometry planning (no gmsh). This is deliberately
#    kept independent of gmsh so it can be unit-tested and previewed
#    (see preview_domain()) without needing gmsh installed at all.
# =========================================================================

def _dedupe_consecutive_points(
    xs: Sequence[float], ys: Sequence[float], tol: float = 1e-10
) -> list[tuple[float, float]]:
    """Remove consecutive duplicate (or numerically coincident) points.

    Real digitized/measured blade coordinates frequently contain repeated
    points (e.g. several points stacked at the trailing edge). A zero- or
    near-zero-length segment makes OCC's spline construction ill-posed, so
    such points must be removed before building the CAD curve.
    """
    pts = [(float(x), float(y)) for x, y in zip(xs, ys)]
    cleaned = [pts[0]]
    for p in pts[1:]:
        dx = p[0] - cleaned[-1][0]
        dy = p[1] - cleaned[-1][1]
        if (dx * dx + dy * dy) ** 0.5 > tol:
            cleaned.append(p)
    return cleaned


def _prepare_surfaces(
    x_upper: Sequence[float],
    y_upper: Sequence[float],
    x_lower: Sequence[float],
    y_lower: Sequence[float],
    dedupe_tol: float = 1e-10,
) -> tuple[list[tuple[float, float]], list[tuple[float, float]],
           list[tuple[float, float]], tuple[float, float], tuple[float, float]]:
    """Clean and close the blade surfaces.

    Both surfaces are assumed ordered LE -> TE. The two surfaces' LE (and
    TE) points are averaged together and forced onto both surfaces so
    upper and lower start/end at *exactly* the same point even if the raw
    data has a small LE/TE gap (common with digitized or CFD-extracted
    surface data). This also guarantees the mean-camber line (built by
    averaging matched points on the two surfaces, see ``_camber_line``)
    starts exactly at the LE and ends exactly at the TE.

    Returns ``(upper, lower, loop, le, te)``: the cleaned/closed upper and
    lower point lists (each LE -> TE), the combined closed blade-loop point
    list (upper LE->TE then lower TE->LE), and the LE/TE points.
    """
    upper = _dedupe_consecutive_points(x_upper, y_upper, dedupe_tol)
    lower = _dedupe_consecutive_points(x_lower, y_lower, dedupe_tol)

    le = ((upper[0][0] + lower[0][0]) / 2.0, (upper[0][1] + lower[0][1]) / 2.0)
    te = ((upper[-1][0] + lower[-1][0]) / 2.0, (upper[-1][1] + lower[-1][1]) / 2.0)

    upper[0], lower[0] = le, le
    upper[-1], lower[-1] = te, te

    loop = upper + list(reversed(lower[1:-1]))  # skip shared LE/TE duplicates
    return upper, lower, loop, le, te


def _cumulative_arclength(pts: np.ndarray) -> np.ndarray:
    d = np.sqrt(np.sum(np.diff(pts, axis=0) ** 2, axis=1))
    return np.concatenate([[0.0], np.cumsum(d)])


def _resample_by_arclength_param(
    pts: Sequence[tuple[float, float]], t_query: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Resample an open polyline at normalized arc-length parameters.

    ``t_query`` in [0, 1], 0 = first point, 1 = last point. Arc length is
    monotonic by construction, so this is robust even where the curve is
    not single-valued in x (e.g. a blunt, near-vertical leading edge),
    unlike interpolating y as a function of x.
    """
    arr = np.asarray(pts, dtype=float)
    s = _cumulative_arclength(arr)
    total = s[-1]
    if total <= 0:
        raise ValueError("Degenerate surface: zero arc length after deduplication.")
    t = s / total
    x = np.interp(t_query, t, arr[:, 0])
    y = np.interp(t_query, t, arr[:, 1])
    return x, y


def _camber_line(
    upper: Sequence[tuple[float, float]],
    lower: Sequence[tuple[float, float]],
    n_samples: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Approximate mean-camber line: point-by-point midpoint of the upper
    and lower surfaces at matched (cosine-clustered) arc-length stations.

    Cosine clustering concentrates samples near the LE and TE, where the
    passage curvature is highest, giving a smoother resulting spline there
    without needing an excessive total point count.
    """
    t = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n_samples)))
    xu, yu = _resample_by_arclength_param(upper, t)
    xl, yl = _resample_by_arclength_param(lower, t)
    return 0.5 * (xu + xl), 0.5 * (yu + yl)


def _passage_midline(
    upper: Sequence[tuple[float, float]],
    lower: Sequence[tuple[float, float]],
    spacing: float,
    n_samples: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Midline of the passage between a visible blade and its hidden neighbor
    one pitch away. This is the curve that will be used for the top/bottom
    periodic boundaries of the mesh domain.

    The midline is simply the mean-camber line translated by +/- N/2 * s in
    y, where s is the pitch and N is the number of visible blades. This
    guarantees that the top and bottom curves differ by exactly N*s in y,
    which is what gmsh's periodic-mesh constraint needs.
    """
    lower = np.array(lower, dtype=float, copy=True)
    lower[:, 1] += spacing  # shift lower surface up by the pitch
    upper = np.asarray(upper, dtype=float)
    x_le = min(lower[0, 0], upper[0, 0])
    x_te = max(lower[-1, 0], upper[-1, 0])
    x_midline = np.linspace(x_le, x_te, n_samples)

    y_upper_est = np.interp(x_midline, upper[:, 0], upper[:, 1])
    y_lower_est = np.interp(x_midline, lower[:, 0], lower[:, 1])
    y_midline = 0.5 * (y_upper_est + y_lower_est)
    y_midline -= 0.5 * spacing  # shift midline down by half the pitch
    return x_midline, y_midline


# ---- self-contained polygon/polygon overlap test (no shapely needed) ----

def _segments_intersect(
    p1: tuple[float, float], p2: tuple[float, float],
    p3: tuple[float, float], p4: tuple[float, float],
) -> bool:
    def ccw(a, b, c):
        return (c[1] - a[1]) * (b[0] - a[0]) - (b[1] - a[1]) * (c[0] - a[0])
    d1, d2 = ccw(p3, p4, p1), ccw(p3, p4, p2)
    d3, d4 = ccw(p1, p2, p3), ccw(p1, p2, p4)
    return ((d1 > 0) != (d2 > 0)) and ((d3 > 0) != (d4 > 0))


def _point_in_polygon(pt: tuple[float, float], poly: Sequence[tuple[float, float]]) -> bool:
    x, y = pt
    inside = False
    n = len(poly)
    j = n - 1
    for i in range(n):
        xi, yi = poly[i]
        xj, yj = poly[j]
        if ((yi > y) != (yj > y)) and (x < (xj - xi) * (y - yi) / (yj - yi + 1e-300) + xi):
            inside = not inside
        j = i
    return inside


def _polygons_overlap(polyA: Sequence[tuple[float, float]], polyB: Sequence[tuple[float, float]]) -> bool:
    """True if the two (closed, simple) polygons intersect at all -- either
    a boundary crossing, or one fully containing the other."""
    nA, nB = len(polyA), len(polyB)
    for i in range(nA):
        a1, a2 = polyA[i], polyA[(i + 1) % nA]
        for j in range(nB):
            b1, b2 = polyB[j], polyB[(j + 1) % nB]
            if _segments_intersect(a1, a2, b1, b2):
                return True
    if _point_in_polygon(polyA[0], polyB):
        return True
    if _point_in_polygon(polyB[0], polyA):
        return True
    return False


@dataclass
class BladeGeometry:
    """Container for a single blade profile and its derived properties."""

    upper: list[tuple[float, float]]
    lower: list[tuple[float, float]]
    loop_points: list[tuple[float, float]]
    le_point: tuple[float, float]
    te_point: tuple[float, float]
    camber_x: np.ndarray = field(init=False)
    camber_y: np.ndarray = field(init=False)
    midline_x: np.ndarray = field(init=False)
    midline_y: np.ndarray = field(init=False)
    x_min: float = field(init=False)
    x_max: float = field(init=False)
    y_min: float = field(init=False)
    y_max: float = field(init=False)

    def build_camber(self, n_samples: int) -> None:
        self.camber_x, self.camber_y = _camber_line(self.upper, self.lower, n_samples)

    def build_midline(self, spacing: float, n_samples: int) -> None:
        self.midline_x, self.midline_y = _passage_midline(self.upper, self.lower, spacing, n_samples)

    def __post_init__(self) -> None:
        xs = [p[0] for p in self.loop_points]
        ys = [p[1] for p in self.loop_points]
        self.x_min, self.x_max = min(xs), max(xs)
        self.y_min, self.y_max = min(ys), max(ys)

    @property
    def chord_x(self) -> float:
        return self.x_max - self.x_min

    @property
    def y_span(self) -> float:
        return self.y_max - self.y_min


def _check_no_blade_overlap(blade: BladeGeometry, spacing: float) -> None:
    """Verify that neighboring stacked blade copies do not physically
    overlap. This is checked ONCE against the base (unshifted) blade,
    which validates *every* adjacent pair in the infinite periodic stack
    (every adjacent pair is a rigid translate of this same base-vs-shifted
    test). Overlap of y-*ranges* between non-adjacent stacked copies is
    normal for a staggered cascade and is NOT checked/flagged here --
    only true 2D polygon intersection is treated as invalid geometry.
    """
    base = blade.loop_points
    for shift in (spacing, -spacing):
        shifted = [(x, y + shift) for x, y in base]
        if _polygons_overlap(base, shifted):
            raise ValueError(
                "Invalid geometry: adjacent blade copies overlap when stacked "
                f"at spacing s={spacing}. Check the input contour and/or the "
                "spacing value (a units mismatch is a common cause)."
            )


@dataclass
class CascadePlan:
    """Everything needed to build the domain, computed once in plain
    Python/numpy so it can be inspected/plotted before touching gmsh."""

    blade: BladeGeometry
    spacing: float
    n_blades_visible: int
    offsets: list[float]
    bottom_shift: float
    top_shift: float
    roi_height: float
    x_le: float
    y_le: float
    x_te: float
    y_te: float
    chord_x: float
    x_inlet: float
    x_outlet: float


def _check_midline_clear(plan: "CascadePlan") -> None:
    """Verify the top/bottom passage-midline boundaries don't cross into a
    neighboring blade's material.

    The midline construction (see module docstring) is only guaranteed to
    produce a valid domain boundary when the blade is slender enough,
    relative to the pitch, that a single curve can separate it from its
    stacked neighbor everywhere along the passage. This is a *weaker*
    requirement than "blade y-extent < spacing" (a curved/cambered blade
    can still be fine even if its bounding-box height exceeds the pitch,
    as long as the actual solid material doesn't get in the way of the
    midline at any x-station), so it's checked directly via true polygon
    geometry rather than inferred from a bounding-box comparison.

    If this check fails, the boolean cut in ``_build_cascade_mesh_impl``
    would silently clip the periodic boundary curves, producing a
    non-periodic domain (surfacing later as a confusing top/bottom
    curve-count mismatch, or a periodicity error from gmsh) -- so this
    raises a clear, actionable error up front instead.
    """
    blade = plan.blade

    def polygon_at(shift: float) -> list[tuple[float, float]]:
        return [(x, y + shift) for x, y in blade.loop_points]

    def midline_points(shift: float) -> list[tuple[float, float]]:
        xs = [plan.x_inlet, plan.x_le, *blade.camber_x[1:-1].tolist(), plan.x_te, plan.x_outlet]
        ys = [plan.y_le + shift, plan.y_le + shift,
              *(blade.camber_y[1:-1] + shift).tolist(),
              plan.y_te + shift, plan.y_te + shift]
        return list(zip(xs, ys))

    # For the bottom boundary, the relevant neighbors are the bottom-most
    # visible blade itself and the hidden blade one further pitch below;
    # symmetrically for the top boundary. Any other, more distant blade
    # copy is (by construction) further away in y than these two, so it
    # cannot be the first one the midline would run into.
    checks = [
        ("bottom", plan.bottom_shift, (plan.offsets[0], plan.offsets[0] - plan.spacing)),
        ("top", plan.top_shift, (plan.offsets[-1], plan.offsets[-1] + plan.spacing)),
    ]
    for name, shift, neighbor_shifts in checks:
        mid_pts = midline_points(shift)
        for nshift in neighbor_shifts:
            poly = polygon_at(nshift)
            crossed = any(
                _segments_intersect(mid_pts[i], mid_pts[i + 1], poly[j], poly[(j + 1) % len(poly)])
                for i in range(len(mid_pts) - 1)
                for j in range(len(poly))
            )
            contained = crossed or _point_in_polygon(mid_pts[0], poly)
            if crossed or contained:
                raise ValueError(
                    f"Invalid geometry: the {name} passage-midline boundary crosses "
                    "into a neighboring blade's material. This blade is too tall/"
                    f"cambered relative to the given spacing (s={plan.spacing:g}) for "
                    "the midline construction to produce a valid domain boundary. Try "
                    "a larger spacing, and double-check for a units mismatch in the "
                    "spacing value."
                )


def plan_cascade(
    x_upper: Sequence[float],
    y_upper: Sequence[float],
    x_lower: Sequence[float],
    y_lower: Sequence[float],
    spacing: float,
    n_blades_visible: int = 2,
    camber_samples: int = 300,
    extension_upstream: float | None = None,
    extension_farfield: float | None = None,
    dedupe_tol: float = 1e-10,
) -> CascadePlan:
    """Pure-Python planning step (no gmsh): validate inputs, build the
    blade loop and mean-camber line, and work out the vertical offsets of
    the N visible blades and the top/bottom periodic-curve shifts.
    """
    if spacing <= 0:
        raise ValueError(f"spacing must be positive, got {spacing}")
    if n_blades_visible < 1:
        raise ValueError(f"n_blades_visible must be >= 1, got {n_blades_visible}")

    upper, lower, loop, le, te = _prepare_surfaces(x_upper, y_upper, x_lower, y_lower, dedupe_tol)
    blade = BladeGeometry(upper, lower, loop, le, te)
    blade.build_midline(spacing, camber_samples)
    blade.build_camber(camber_samples)

    blade_scale = max(blade.chord_x, blade.y_span)
    if spacing > 50 * blade_scale or spacing < 0.02 * blade_scale:
        print(
            f"[cascade_mesh] WARNING: spacing (s={spacing:g}) is very different in "
            f"scale from the blade profile (characteristic size {blade_scale:g}). "
            "Double-check units if this is unintentional."
        )

    _check_no_blade_overlap(blade, spacing)

    n = n_blades_visible
    offsets = [(i - (n - 1) / 2.0) * spacing for i in range(n)]
    bottom_shift = -0.5 * n * spacing
    top_shift = 0.5 * n * spacing
    roi_height = top_shift - bottom_shift  # == n * spacing

    chord_x = blade.chord_x
    if extension_upstream is None:
        extension_upstream = 1.0 * chord_x
    if extension_farfield is None:
        extension_farfield = 2.0 * chord_x

    x_le, y_le = blade.midline_x[0], blade.midline_y[0]
    x_te, y_te = blade.midline_x[-1], blade.midline_y[-1]

    x_inlet = min(blade.x_min, x_le) - extension_upstream
    x_outlet = max(blade.x_max, x_te) + extension_farfield

    plan = CascadePlan(
        blade=blade, spacing=spacing, n_blades_visible=n, offsets=offsets,
        bottom_shift=bottom_shift, top_shift=top_shift, roi_height=roi_height,
        x_le=x_le, y_le=y_le, x_te=x_te, y_te=y_te, chord_x=chord_x,
        x_inlet=x_inlet, x_outlet=x_outlet,
    )
    _check_midline_clear(plan)
    return plan


def preview_domain(plan: CascadePlan, save_path: str | None = None, show: bool = False):
    """Quick matplotlib sanity check of the planned domain -- needs no
    gmsh. Plots the N visible blades, one hidden neighbor on each side for
    context, and the top/bottom periodic (passage-midline) curves. Useful
    to visually confirm the geometry before spending time on the full
    mesh generation.
    """
    import matplotlib
    if save_path is not None and not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    blade = plan.blade
    fig, ax = plt.subplots(figsize=(6, 9))

    for i, off in enumerate(plan.offsets):
        xs = [p[0] for p in blade.loop_points] + [blade.loop_points[0][0]]
        ys = [p[1] + off for p in blade.loop_points] + [blade.loop_points[0][1] + off]
        ax.plot(xs, ys, "b-", lw=1.5, label="visible blade" if i == 0 else None)

    for off in (plan.offsets[0] - plan.spacing, plan.offsets[-1] + plan.spacing):
        xs = [p[0] for p in blade.loop_points] + [blade.loop_points[0][0]]
        ys = [p[1] + off for p in blade.loop_points] + [blade.loop_points[0][1] + off]
        ax.plot(xs, ys, color="gray", lw=1, ls="--",
                label="hidden neighbor" if off < plan.offsets[0] else None)

    def full_boundary(shift):
        xs = [plan.x_inlet, plan.x_le, *blade.midline_x[1:-1], plan.x_te, plan.x_outlet]
        ys = [plan.y_le + shift, plan.y_le + shift, *(blade.midline_y[1:-1] + shift),
              plan.y_te + shift, plan.y_te + shift]
        return xs, ys

    bx, by = full_boundary(plan.bottom_shift)
    tx, ty = full_boundary(plan.top_shift)
    ax.plot(bx, by, "r-", lw=2, label="periodic_bottom")
    ax.plot(tx, ty, "g-", lw=2, label="periodic_top")
    ax.axvline(plan.x_inlet, color="k", lw=0.8, label="inlet")
    ax.axvline(plan.x_outlet, color="k", lw=0.8, ls=":", label="outlet")

    ax.set_aspect("equal")
    ax.legend(fontsize=8, loc="best")
    ax.set_title(f"N={plan.n_blades_visible} visible blades, spacing={plan.spacing:.6g}")
    ax.set_xlabel("x"); ax.set_ylabel("y")

    if save_path is not None:
        fig.savefig(save_path, dpi=130, bbox_inches="tight")
        print(f"[cascade_mesh] preview saved to {save_path}")
    if show:
        plt.show()
    return fig, ax


# =========================================================================
# 2) gmsh/OCC mesh construction. Only imported/used inside build_cascade_mesh
#    so that plan_cascade()/preview_domain() work with no gmsh installed.
# =========================================================================

def build_cascade_mesh(
    x_upper: Sequence[float],
    y_upper: Sequence[float],
    x_lower: Sequence[float],
    y_lower: Sequence[float],
    spacing: float,
    *,
    n_blades_visible: int = 2,
    n_inflation_layers: int = 20,
    first_layer_height: float = 2e-6,
    inflation_growth_rate: float = 1.2,
    le_te_refinement_factor: float = 4.0,
    le_te_refinement_radius: float = 0.08,
    extension_upstream: float | None = None,
    extension_farfield: float | None = None,
    mesh_size_blade: float | None = None,
    mesh_size_farfield: float | None = None,
    mesh_transition_distance: float | None = None,
    inflation_total_thickness: float | None = None,
    camber_samples: int = 300,
    mesh_algorithm: int = 6,
    recombine_boundary_layer: bool = True,
    geom_tolerance: float | None = None,
    mesh_filename: str = "cascade.msh",
    output_folder: str = "./output",
    gui: bool = False,
) -> str:
    """Build and mesh a 2D blade-cascade fluid domain.

    Parameters
    ----------
    x_upper, y_upper, x_lower, y_lower
        Point coordinates of the blade's upper and lower surfaces, each
        ordered from the leading edge to the trailing edge.
    spacing
        Blade-to-blade pitch ``s`` (y-translation between neighboring
        blades in the row).
    n_blades_visible
        Number ``N`` of full blade passages the mesh domain should span
        (domain height = ``N * spacing``). These N blades are always left
        completely intact -- the domain's top/bottom boundaries follow the
        passage midline and (once ``_check_midline_clear`` passes) can
        never clip a blade (see module docstring).
    n_inflation_layers, first_layer_height, inflation_growth_rate
        Wall-normal inflation (prism/BL) layer parameters applied to every
        blade wall: number of layers, height of the first cell off the
        wall, and the geometric growth ratio between successive layers.
    inflation_total_thickness
        Optional cap on the total inflation-layer thickness. If omitted it
        is computed from the layer count/height/growth-rate (geometric
        series sum).
    le_te_refinement_factor
        Local mesh-size divisor applied near each blade's leading and
        trailing edges: target size there is
        ``mesh_size_blade / le_te_refinement_factor``.
    le_te_refinement_radius
        Radius of the LE/TE refinement zone, as a fraction of axial chord.
    extension_upstream, extension_farfield
        Length of the rectangular extensions upstream (inlet block) and
        downstream (outlet block) of the blade row. Default to 1.0 and 2.0
        axial chords if not given.
    mesh_size_blade
        Target element size on/near the blade surfaces. Defaults to
        ``chord / 120``.
    mesh_size_farfield
        Target element size far from the blades (inlet/outlet/periodic
        boundaries). Defaults to ``chord / 8``.
    mesh_transition_distance
        Distance from the blade walls over which element size grows from
        ``mesh_size_blade`` up to ``mesh_size_farfield``. Defaults to
        ``3 * chord``. This must be small enough relative to the domain
        that the far corners actually reach ``mesh_size_farfield``, or the
        whole domain stays needlessly fine.
    camber_samples
        Number of points used to build the mean-camber / passage-midline
        spline (also controls the periodic-boundary spline resolution).
    mesh_algorithm
        gmsh 2D meshing algorithm id (6 = Frontal-Delaunay).
    recombine_boundary_layer
        If True, inflation-layer elements are recombined into quads; the
        far-field triangulation is left as triangles.
    geom_tolerance
        Absolute tolerance (in the input's length units) used both to spot
        near-duplicate points and, after the boolean cut, to classify
        domain boundary curves by matching boundary-vertex coordinates
        against the (exactly known) planned geometry. OCC's boolean kernel
        introduces numerical fuzz into resulting curve coordinates --
        observed from ~1e-7 for simple line/line intersections up to
        ~1e-4 * (blade size) for curve/line intersections against a
        many-point interpolated spline (as real blade surface data
        typically is) -- so this must sit comfortably above that. If None
        (the default), it's computed automatically as
        ``1e-2 * max(chord, blade y-extent)``.
    mesh_filename, output_folder
        Where to write the resulting mesh file (format inferred from the
        filename extension, e.g. ``.msh``, ``.su2``, ``.cgns``).
    gui
        If True, opens the interactive gmsh GUI after meshing.

    Returns
    -------
    str
        Full path to the written mesh file.
    """
    import gmsh  # imported here so plan_cascade()/preview_domain() don't need gmsh

    # plan_cascade() runs both validity checks (no true blade/blade overlap,
    # and the top/bottom midline clear of neighboring blade material) before
    # returning, so by this point the domain is known to be geometrically
    # sound -- any failure below points to a numerical/tolerance issue
    # rather than an invalid input.
    plan = plan_cascade(
        x_upper, y_upper, x_lower, y_lower, spacing,
        n_blades_visible=n_blades_visible, camber_samples=camber_samples,
        extension_upstream=extension_upstream, extension_farfield=extension_farfield,
    )

    if mesh_size_blade is None:
        mesh_size_blade = plan.chord_x / 120.0
    if mesh_size_farfield is None:
        mesh_size_farfield = plan.chord_x / 8.0
    if mesh_transition_distance is None:
        mesh_transition_distance = 3.0 * plan.chord_x
    if inflation_total_thickness is None:
        r, n = inflation_growth_rate, n_inflation_layers
        if abs(r - 1.0) < 1e-12:
            inflation_total_thickness = first_layer_height * n
        else:
            inflation_total_thickness = first_layer_height * (r ** n - 1.0) / (r - 1.0)
    if geom_tolerance is None:
        geom_tolerance = 1e-2 * max(plan.chord_x, plan.blade.y_span)

    gmsh.initialize()
    try:
        return _build_cascade_mesh_impl(
            gmsh=gmsh, plan=plan,
            mesh_size_blade=mesh_size_blade,
            mesh_size_farfield=mesh_size_farfield,
            mesh_transition_distance=mesh_transition_distance,
            inflation_total_thickness=inflation_total_thickness,
            n_inflation_layers=n_inflation_layers,
            first_layer_height=first_layer_height,
            inflation_growth_rate=inflation_growth_rate,
            le_te_refinement_factor=le_te_refinement_factor,
            le_te_refinement_radius=le_te_refinement_radius,
            mesh_algorithm=mesh_algorithm,
            recombine_boundary_layer=recombine_boundary_layer,
            geom_tol=geom_tolerance,
            mesh_filename=mesh_filename,
            output_folder=output_folder,
            gui=gui,
        )
    finally:
        gmsh.finalize()


def _build_cascade_mesh_impl(
    *, gmsh, plan: CascadePlan,
    mesh_size_blade: float, mesh_size_farfield: float, mesh_transition_distance: float,
    inflation_total_thickness: float, n_inflation_layers: int, first_layer_height: float,
    inflation_growth_rate: float, le_te_refinement_factor: float, le_te_refinement_radius: float,
    mesh_algorithm: int, recombine_boundary_layer: bool, geom_tol: float,
    mesh_filename: str, output_folder: str, gui: bool,
) -> str:
    """Everything that happens *after* gmsh.initialize(), factored out so
    the caller can guarantee gmsh.finalize() runs (via try/finally)."""
    blade = plan.blade
    occ = gmsh.model.occ
    gmsh.model.add("cascade")

    # -----------------------------------------------------------------
    # A) Outer domain boundary: one closed wire made of 8 curves
    #    (inlet line, 3 bottom segments, outlet line, 3 top segments).
    # -----------------------------------------------------------------
    def build_side(shift: float):
        """Build the flat-extension + camber-spline + flat-extension
        boundary at vertical offset `shift`. Returns the three curve tags
        (upstream line, camber spline, downstream line) and the two end
        point tags (at x_inlet and x_outlet)."""
        p_start = occ.addPoint(plan.x_inlet, plan.y_le + shift, 0.0)
        p_le = occ.addPoint(plan.x_le, plan.y_le + shift, 0.0)
        line_up = occ.addLine(p_start, p_le)

        mid_tags = [occ.addPoint(float(x), float(y) + shift, 0.0)
                    for x, y in zip(blade.camber_x[1:-1], blade.camber_y[1:-1])]
        p_te = occ.addPoint(plan.x_te, plan.y_te + shift, 0.0)
        spline_pts = [p_le] + mid_tags + [p_te]
        spline = occ.addSpline(spline_pts)

        p_end = occ.addPoint(plan.x_outlet, plan.y_te + shift, 0.0)
        line_down = occ.addLine(p_te, p_end)
        return (line_up, spline, line_down), (p_start, p_end)

    (bot_up, bot_spline, bot_down), (p_bot_in, p_bot_out) = build_side(plan.bottom_shift)
    (top_up, top_spline, top_down), (p_top_in, p_top_out) = build_side(plan.top_shift)

    inlet_line = occ.addLine(p_bot_in, p_top_in)
    outlet_line = occ.addLine(p_bot_out, p_top_out)

    outer_loop = occ.addCurveLoop([
        bot_up, bot_spline, bot_down, outlet_line,
        -top_down, -top_spline, -top_up, -inlet_line,
    ])
    domain_surf = occ.addPlaneSurface([outer_loop])

    # -----------------------------------------------------------------
    # B) One closed-curve blade solid per visible blade.
    # -----------------------------------------------------------------
    blade_surface_tags = []
    for off in plan.offsets:
        shifted_pts = [(x, y + off) for x, y in blade.loop_points]
        pt_tags = [occ.addPoint(x, y, 0.0, mesh_size_blade) for x, y in shifted_pts[:-1]]
        pt_tags.append(pt_tags[0])  # close the loop
        spline_tag = occ.addSpline(pt_tags)
        loop_tag = occ.addCurveLoop([spline_tag])
        blade_surface_tags.append(occ.addPlaneSurface([loop_tag]))

    # -----------------------------------------------------------------
    # C) Boolean CUT: subtract the blade solids from the domain.
    # -----------------------------------------------------------------
    fluid_dimtags, _ = occ.cut(
        [(2, domain_surf)], [(2, t) for t in blade_surface_tags],
        removeObject=True, removeTool=True,
    )
    occ.synchronize()
    fluid_surface_tags = [tag for (dim, tag) in fluid_dimtags if dim == 2]
    if not fluid_surface_tags:
        raise RuntimeError("Boolean cut produced no fluid surface; check input geometry.")

    # -----------------------------------------------------------------
    # D) Classify every boundary curve. Every boundary vertex of this
    #    geometry sits at exactly one of four x-stations (x_inlet, x_le,
    #    x_te, x_outlet) with a known y-value at every valid shift, so
    #    classification is exact point matching, not fuzzy search -- as
    #    long as geom_tol sits comfortably above OCC's own numerical fuzz.
    #    Both curve endpoints are checked (not just one) so a wrongly-
    #    oriented or ambiguous getBoundary() ordering can't silently
    #    misclassify a curve.
    # -----------------------------------------------------------------
    def ref_y_at(x0: float) -> float | None:
        if abs(x0 - plan.x_inlet) < geom_tol or abs(x0 - plan.x_le) < geom_tol:
            return plan.y_le
        if abs(x0 - plan.x_te) < geom_tol or abs(x0 - plan.x_outlet) < geom_tol:
            return plan.y_te
        return None

    curves_inlet, curves_outlet = [], []
    curves_periodic_top, curves_periodic_bottom = [], []
    curves_blade = []

    seen = set()
    for surf_tag in fluid_surface_tags:
        boundary = gmsh.model.getBoundary(
            [(2, surf_tag)], combined=False, oriented=False, recursive=False
        )
        for dim, tag in boundary:
            if dim != 1 or tag in seen:
                continue
            seen.add(tag)

            xmin, ymin, _, xmax, ymax, _ = gmsh.model.getBoundingBox(1, tag)
            ctype = gmsh.model.getType(1, tag)

            if ctype == "Line":
                is_vertical = abs(xmax - xmin) < geom_tol
                if is_vertical and abs(xmin - plan.x_inlet) < geom_tol and abs(xmax - plan.x_inlet) < geom_tol:
                    curves_inlet.append(tag)
                    continue
                if is_vertical and abs(xmin - plan.x_outlet) < geom_tol and abs(xmax - plan.x_outlet) < geom_tol:
                    curves_outlet.append(tag)
                    continue

            verts = gmsh.model.getBoundary(
                [(1, tag)], combined=False, oriented=False, recursive=False
            )
            matches = set()
            for _, ptag in verts:
                x0, y0, _ = gmsh.model.getValue(0, ptag, [])
                ref = ref_y_at(x0)
                if ref is None:
                    continue
                if abs(y0 - (ref + plan.top_shift)) < geom_tol:
                    matches.add("top")
                elif abs(y0 - (ref + plan.bottom_shift)) < geom_tol:
                    matches.add("bottom")

            if matches == {"top"}:
                curves_periodic_top.append(tag)
            elif matches == {"bottom"}:
                curves_periodic_bottom.append(tag)
            elif matches == {"top", "bottom"}:
                # A curve touching both periodic boundaries would mean the
                # domain is only one cell tall in the worst case, or (more
                # likely) that geom_tol is set too loose for this geometry.
                raise RuntimeError(
                    f"Curve {tag} appears to touch both the top and bottom "
                    "periodic boundaries -- geom_tolerance may be too large, "
                    "or the domain height too small, for this blade profile."
                )
            else:
                curves_blade.append(tag)

    n_visible = plan.n_blades_visible
    if len(curves_blade) != n_visible:
        print(
            f"[cascade_mesh] WARNING: expected {n_visible} blade boundary curves "
            f"(one per visible blade), found {len(curves_blade)}. Geometry "
            "classification may be off -- inspect the mesh before trusting the "
            "'blade' physical group."
        )

    # -----------------------------------------------------------------
    # E) Mesh size fields: fine near blade walls, coarser far away, with
    #    extra refinement near each blade's leading/trailing edge.
    # -----------------------------------------------------------------
    gmsh.model.mesh.field.add("Distance", 1)
    gmsh.model.mesh.field.setNumbers(1, "CurvesList", curves_blade)
    gmsh.model.mesh.field.setNumber(1, "Sampling", 200)

    gmsh.model.mesh.field.add("Threshold", 2)
    gmsh.model.mesh.field.setNumber(2, "InField", 1)
    gmsh.model.mesh.field.setNumber(2, "SizeMin", mesh_size_blade)
    gmsh.model.mesh.field.setNumber(2, "SizeMax", mesh_size_farfield)
    gmsh.model.mesh.field.setNumber(2, "DistMin", inflation_total_thickness)
    gmsh.model.mesh.field.setNumber(2, "DistMax", mesh_transition_distance)

    # Leading/trailing-edge local refinement. Note: this creates one new
    # helper CAD point per LE/TE per visible blade, purely to anchor a
    # Distance field -- it is never embedded in any curve or surface, so
    # gmsh does not mesh it as a 0-D element (verified: the output mesh
    # file contains no dim=0 elements). Because this architecture only
    # ever builds the N *visible* blades (no extra "margin" copies), every
    # such helper point sits exactly on a blade that is actually part of
    # the final domain.
    le_te_size = mesh_size_blade / le_te_refinement_factor
    le_te_radius_abs = le_te_refinement_radius * plan.chord_x
    field_id = 3
    le_te_threshold_fields = []
    for off in plan.offsets:
        for (x_pt, y_pt) in ((plan.x_le, plan.y_le + off), (plan.x_te, plan.y_te + off)):
            p_tag = occ.addPoint(x_pt, y_pt, 0.0)
            occ.synchronize()
            gmsh.model.mesh.field.add("Distance", field_id)
            gmsh.model.mesh.field.setNumbers(field_id, "PointsList", [p_tag])
            gmsh.model.mesh.field.add("Threshold", field_id + 1)
            gmsh.model.mesh.field.setNumber(field_id + 1, "InField", field_id)
            gmsh.model.mesh.field.setNumber(field_id + 1, "SizeMin", le_te_size)
            # SizeMax must match the global far-field size, not mesh_size_blade:
            # these fields are combined via "Min" with field 2, so a SizeMax of
            # only mesh_size_blade would incorrectly cap the whole domain to it.
            gmsh.model.mesh.field.setNumber(field_id + 1, "SizeMax", mesh_size_farfield)
            gmsh.model.mesh.field.setNumber(field_id + 1, "DistMin", 0.0)
            gmsh.model.mesh.field.setNumber(field_id + 1, "DistMax", le_te_radius_abs)
            le_te_threshold_fields.append(field_id + 1)
            field_id += 2

    gmsh.model.mesh.field.add("Min", field_id)
    gmsh.model.mesh.field.setNumbers(field_id, "FieldsList", [2] + le_te_threshold_fields)
    gmsh.model.mesh.field.setAsBackgroundMesh(field_id)

    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)

    # -----------------------------------------------------------------
    # F) Wall-normal inflation (boundary) layers on every blade wall.
    # -----------------------------------------------------------------
    bl_field = field_id + 1
    gmsh.model.mesh.field.add("BoundaryLayer", bl_field)
    gmsh.model.mesh.field.setNumbers(bl_field, "CurvesList", curves_blade)
    gmsh.model.mesh.field.setNumber(bl_field, "hwall_n", first_layer_height)
    gmsh.model.mesh.field.setNumber(bl_field, "ratio", inflation_growth_rate)
    gmsh.model.mesh.field.setNumber(bl_field, "NbLayers", n_inflation_layers)
    gmsh.model.mesh.field.setNumber(bl_field, "thickness", inflation_total_thickness)
    gmsh.model.mesh.field.setNumber(bl_field, "Quads", 1 if recombine_boundary_layer else 0)
    gmsh.model.mesh.field.setAsBoundaryLayer(bl_field)

    # -----------------------------------------------------------------
    # G) Periodic top/bottom boundary: translation by (0, roi_height, 0).
    #    Pair each top segment with the bottom segment sharing its x-extent.
    # -----------------------------------------------------------------
    if len(curves_periodic_top) != len(curves_periodic_bottom) or not curves_periodic_top:
        raise RuntimeError(
            f"Periodic top/bottom curve counts don't match "
            f"({len(curves_periodic_top)} top vs {len(curves_periodic_bottom)} bottom); "
            "the domain cannot be made periodic. This should not happen given "
            "plan_cascade()'s pre-flight checks already passed -- please report "
            "this as a bug, including the input geometry and spacing used."
        )

    def bbox_x(tag: int) -> tuple[float, float]:
        xmin, _, _, xmax, _, _ = gmsh.model.getBoundingBox(1, tag)
        return xmin, xmax

    top_sorted = sorted(curves_periodic_top, key=lambda t: bbox_x(t)[0])
    bottom_sorted = sorted(curves_periodic_bottom, key=lambda t: bbox_x(t)[0])
    translation = [1, 0, 0, 0, 0, 1, 0, plan.roi_height, 0, 0, 1, 0, 0, 0, 0, 1]
    for top_tag, bot_tag in zip(top_sorted, bottom_sorted):
        tx0, tx1 = bbox_x(top_tag)
        bx0, bx1 = bbox_x(bot_tag)
        if abs(tx0 - bx0) > geom_tol or abs(tx1 - bx1) > geom_tol:
            raise RuntimeError(
                f"Could not match periodic top curve {top_tag} (x in [{tx0:.6g}, "
                f"{tx1:.6g}]) to a bottom curve with the same x-extent (closest "
                f"candidate {bot_tag}: [{bx0:.6g}, {bx1:.6g}]). Periodicity cannot "
                "be enforced."
            )
        gmsh.model.mesh.setPeriodic(1, [top_tag], [bot_tag], translation)

    # -----------------------------------------------------------------
    # H) Physical groups.
    # -----------------------------------------------------------------
    def tag_group(dim: int, tags: list[int], name: str) -> None:
        if not tags:
            print(f"[cascade_mesh] WARNING: physical group '{name}' has no entities.")
            return
        pg = gmsh.model.addPhysicalGroup(dim, tags)
        gmsh.model.setPhysicalName(dim, pg, name)

    tag_group(1, curves_inlet, "inlet")
    tag_group(1, curves_outlet, "outlet")
    tag_group(1, curves_periodic_top, "periodic_top")
    tag_group(1, curves_periodic_bottom, "periodic_bottom")
    tag_group(1, curves_blade, "blade")

    fluid_pg = gmsh.model.addPhysicalGroup(2, fluid_surface_tags)
    gmsh.model.setPhysicalName(2, fluid_pg, "fluid")

    # -----------------------------------------------------------------
    # I) Mesh generation and output.
    # -----------------------------------------------------------------
    gmsh.option.setNumber("Mesh.Algorithm", mesh_algorithm)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.model.mesh.generate(2)

    os.makedirs(output_folder, exist_ok=True)
    out_path = os.path.join(output_folder, mesh_filename)
    gmsh.write(out_path)

    print(
        f"[cascade_mesh] Wrote mesh with {len(fluid_surface_tags)} fluid surface(s), "
        f"{len(curves_blade)} blade curve(s) to: {out_path}"
    )

    if gui:
        gmsh.fltk.run()

    return out_path
