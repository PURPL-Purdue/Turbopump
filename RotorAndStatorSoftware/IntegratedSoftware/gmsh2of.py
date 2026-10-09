"""
I gave my cpp code to ChatGPT to turn into python - Aman


gmsh2of.py
Convert a Gmsh legacy ASCII v2.x 2-D mesh (triangles/quads) to an
OpenFOAM polyMesh.

Features
--------
* Gmsh 2.2 ASCII $Nodes/$Elements
* 2-D triangles (type 2) and quads (type 3)
* 1-D physical line groups become OpenFOAM patches
* Translational periodic pairs become OpenFOAM cyclic patches
* A finite extrusion thickness is used in z; front/back are `empty`
  patches, so this remains a 2-D OpenFOAM case.
* Mesh topology is reconstructed from the 2-D cell connectivity rather
  than relying on Gmsh's element ordering.

Example
-------
python gmsh2of.py stator_cascade_v2.msh \
    -o constant/polyMesh \
    --periodic periodic_bottom periodic_top \
    --thickness 1.0

For several periodic pairs:
    --periodic bottom top --periodic anotherA anotherB

The script writes:
    points
    faces
    owner
    neighbour
    boundary
"""

from __future__ import annotations

import argparse
import math
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


@dataclass
class Cell:
    nodes: list[int]


@dataclass
class Edge:
    a: int
    b: int
    owner: int
    neighbor: int = -1
    physical_name: str | None = None


def strip_quotes(s: str) -> str:
    if len(s) >= 2 and s[0] == '"' and s[-1] == '"':
        return s[1:-1]
    return s.strip('"')


def read_gmsh22(path: Path):
    """
    Read legacy ASCII Gmsh 2.x.

    Returns
    -------
    points2d : list[(x,y)]
    cells     : list[Cell]
    line_groups : dict[name, list[(node_a,node_b)]]
    physical_names : dict[(dimension,tag), name]
    """
    text = path.read_text()
    lines = text.splitlines()
    i = 0

    nodes: dict[int, tuple[float, float]] = {}
    physical_names: dict[tuple[int, int], str] = {}
    raw_elements = []

    while i < len(lines):
        line = lines[i].strip()

        if line == "$MeshFormat":
            version = float(lines[i + 1].split()[0])
            if version >= 4.0:
                raise ValueError(
                    f"Gmsh version {version} detected. This utility expects "
                    "legacy ASCII Gmsh v2.x. Export with `gmsh -format msh2`."
                )
            i += 3
            continue

        if line == "$PhysicalNames":
            n = int(lines[i + 1].strip())
            for j in range(n):
                p = lines[i + 2 + j].split(maxsplit=2)
                dim = int(p[0])
                tag = int(p[1])
                name = strip_quotes(p[2].strip())
                physical_names[(dim, tag)] = name
            i += n + 3
            continue

        if line == "$Nodes":
            n = int(lines[i + 1].strip())
            for j in range(n):
                p = lines[i + 2 + j].split()
                gmsh_id = int(p[0])
                nodes[gmsh_id] = (float(p[1]), float(p[2]))
            i += n + 3
            continue

        if line == "$Elements":
            n = int(lines[i + 1].strip())
            for j in range(n):
                p = lines[i + 2 + j].split()
                eid = int(p[0])
                etype = int(p[1])
                ntags = int(p[2])
                tags = [int(x) for x in p[3:3 + ntags]]
                ids = [int(x) for x in p[3 + ntags:]]

                # type 1 = line, 2 = triangle, 3 = quadrilateral.
                if etype in (1, 2, 3):
                    raw_elements.append((eid, etype, tags[0] if tags else -1, ids))
            i += n + 3
            continue

        i += 1

    if not nodes:
        raise ValueError("No $Nodes section found.")
    if not raw_elements:
        raise ValueError("No supported line/triangle/quad elements found.")

    gmsh_to_idx = {gid: k for k, gid in enumerate(nodes)}
    points2d = [nodes[gid] for gid in nodes]

    cells: list[Cell] = []
    line_groups: dict[str, list[tuple[int, int]]] = defaultdict(list)

    for _, etype, physical_tag, ids in raw_elements:
        if etype == 2:
            if len(ids) != 3:
                raise ValueError("Malformed Gmsh triangle.")
            cells.append(Cell([gmsh_to_idx[x] for x in ids]))

        elif etype == 3:
            if len(ids) != 4:
                raise ValueError("Malformed Gmsh quadrilateral.")
            cells.append(Cell([gmsh_to_idx[x] for x in ids]))

        elif etype == 1:
            if len(ids) != 2:
                raise ValueError("Malformed Gmsh line.")
            name = physical_names.get((1, physical_tag), "unnamed")
            line_groups[name].append(
                (gmsh_to_idx[ids[0]], gmsh_to_idx[ids[1]])
            )

    if not cells:
        raise ValueError("No 2-D triangle/quad cells found.")

    return points2d, cells, dict(line_groups)


def signed_area(points2d, nodes):
    a = 0.0
    for i, n0 in enumerate(nodes):
        n1 = nodes[(i + 1) % len(nodes)]
        x0, y0 = points2d[n0]
        x1, y1 = points2d[n1]
        a += x0 * y1 - x1 * y0
    return 0.5 * a


def normalize_cells(points2d, cells):
    """Ensure every cell is CCW, matching the convention used by the C++ reader."""
    for c in cells:
        a = signed_area(points2d, c.nodes)
        if abs(a) < 1e-14:
            raise ValueError("Degenerate triangle/quad encountered.")
        if a < 0.0:
            c.nodes.reverse()


def build_2d_edges(cells, line_groups):
    """
    Build one side face per unique 2-D edge.

    For a conformal mesh, an edge occurs once for a boundary edge and twice
    for an internal edge. Boundary physical names are recovered from Gmsh
    line elements using an order-independent node pair.
    """
    line_name_by_key = {}
    for name, lines in line_groups.items():
        for a, b in lines:
            key = tuple(sorted((a, b)))
            if key in line_name_by_key and line_name_by_key[key] != name:
                raise ValueError(
                    f"2-D edge {key} belongs to multiple physical line groups: "
                    f"{line_name_by_key[key]!r}, {name!r}"
                )
            line_name_by_key[key] = name

    edge_map = {}
    edges: list[Edge] = []

    for ci, cell in enumerate(cells):
        nn = cell.nodes
        for j, a in enumerate(nn):
            b = nn[(j + 1) % len(nn)]
            key = tuple(sorted((a, b)))

            if key not in edge_map:
                edge_map[key] = len(edges)
                edges.append(Edge(a=a, b=b, owner=ci))
            else:
                e = edges[edge_map[key]]
                if e.neighbor != -1:
                    raise ValueError(
                        f"Non-manifold edge {key}: shared by more than two cells."
                    )
                e.neighbor = ci

    for e in edges:
        if e.neighbor == -1:
            e.physical_name = line_name_by_key.get(
                tuple(sorted((e.a, e.b))), "unnamed"
            )

    # Warn about physical line elements that do not correspond to a cell edge.
    mesh_boundary_keys = {
        tuple(sorted((e.a, e.b))) for e in edges if e.neighbor == -1
    }
    unmatched = []
    for name, lines in line_groups.items():
        for a, b in lines:
            if tuple(sorted((a, b))) not in mesh_boundary_keys:
                unmatched.append((name, a, b))
    if unmatched:
        print(
            f"Warning: {len(unmatched)} Gmsh physical line elements do not "
            "match a reconstructed boundary edge."
        )

    return edges


def patch_edge_ids(edges):
    d = defaultdict(list)
    for i, e in enumerate(edges):
        if e.neighbor == -1:
            d[e.physical_name or "unnamed"].append(i)
    return d


def edge_midpoint(points2d, e):
    x0, y0 = points2d[e.a]
    x1, y1 = points2d[e.b]
    return ((x0 + x1) * 0.5, (y0 + y1) * 0.5)


def centroid_of_edges(points2d, edges, ids):
    if not ids:
        raise ValueError("Cannot calculate centroid of empty patch.")
    sx = sy = 0.0
    for i in ids:
        x, y = edge_midpoint(points2d, edges[i])
        sx += x
        sy += y
    return sx / len(ids), sy / len(ids)


def periodic_pair_edges(points2d, edges, name_a, name_b, tolerance, auto=True):
    """
    Match boundary edges from name_a to name_b by midpoint translation.

    Returns a dict edgeA -> edgeB. This intentionally mirrors the C++ logic:
    translation is centroid(B)-centroid(A), followed by nearest-midpoint matching.
    """
    groups = patch_edge_ids(edges)
    A = groups.get(name_a, [])
    B = groups.get(name_b, [])

    if not A:
        raise ValueError(f"No boundary edges found in physical group {name_a!r}.")
    if not B:
        raise ValueError(f"No boundary edges found in physical group {name_b!r}.")
    if len(A) != len(B):
        raise ValueError(
            f"Periodic face-count mismatch: {name_a!r} has {len(A)} edges, "
            f"{name_b!r} has {len(B)}."
        )

    ca = centroid_of_edges(points2d, edges, A)
    cb = centroid_of_edges(points2d, edges, B)
    translation = (cb[0] - ca[0], cb[1] - ca[1]) if auto else (0.0, 0.0)

    remaining = set(B)
    matches = {}
    max_error = 0.0

    for ia in A:
        xa, ya = edge_midpoint(points2d, edges[ia])
        target = (xa + translation[0], ya + translation[1])

        best = None
        best_d = float("inf")
        for ib in remaining:
            xb, yb = edge_midpoint(points2d, edges[ib])
            d = math.hypot(xb - target[0], yb - target[1])
            if d < best_d:
                best_d = d
                best = ib

        if best is None or best_d > tolerance:
            raise ValueError(
                f"Could not periodically match {name_a!r} edge {ia} to "
                f"{name_b!r}: closest midpoint error={best_d:.6e}, "
                f"tolerance={tolerance:.6e}, translation={translation}."
            )

        matches[ia] = best
        remaining.remove(best)
        max_error = max(max_error, best_d)

    return matches, translation, max_error


def make_periodic_pairs(points2d, edges, requested_pairs, tolerance):
    """Return set of periodic edge IDs and pair metadata."""
    all_periodic = set()
    pairs = []

    for name_a, name_b in requested_pairs:
        matches, translation, maxerr = periodic_pair_edges(
            points2d, edges, name_a, name_b, tolerance
        )
        for ea, eb in matches.items():
            if ea in all_periodic or eb in all_periodic:
                raise ValueError(
                    "An edge was assigned to more than one periodic pair."
                )
            all_periodic.add(ea)
            all_periodic.add(eb)

        pairs.append(
            {
                "name_a": name_a,
                "name_b": name_b,
                "matches": matches,
                "translation": translation,
                "max_error": maxerr,
                "tolerance": tolerance,
            }
        )

        print(
            f"Periodic {name_a} <-> {name_b}: {len(matches)} face pairs, "
            f"translation=({translation[0]:.12g}, {translation[1]:.12g}), "
            f"max midpoint error={maxerr:.3e}"
        )

    return all_periodic, pairs


def format_header(class_name, object_name):
    return f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       {class_name};
    location    "constant/polyMesh";
    object      {object_name};
}}

// ************************************************************************* //
"""


def write_points(out, points2d, thickness):
    """
    Two z planes are generated. Original 2-D node i becomes:
      i       -> z=-thickness/2
      i+N     -> z=+thickness/2
    """
    n = len(points2d)
    z0 = -0.5 * thickness
    z1 = +0.5 * thickness

    with (out / "points").open("w") as f:
        f.write(format_header("vectorField", "points"))
        f.write(f"{2*n}\n(\n")
        for x, y in points2d:
            f.write(f"    ({x:.16g} {y:.16g} {z0:.16g})\n")
        for x, y in points2d:
            f.write(f"    ({x:.16g} {y:.16g} {z1:.16g})\n")
        f.write(")\n")


def side_face(e, npts):
    """
    Cell is CCW. Edge a->b therefore has outward side normal to the right.
    The vertex order below gives that outward orientation.
    """
    return [e.a, e.b, e.b + npts, e.a + npts]


def periodic_partner_face(e_a, e_b, points2d, npts, translation, tol):
    """
    Construct the cyclic partner face with OpenFOAM-compatible ordering.

    If A has endpoint sequence a0 -> a1, the translated B edge is found by
    matching a0+T and a1+T to B's endpoints.  The B face is then written as

        b1, b0, b0', b1'

    rather than simply using B's native edge orientation.  Thus the two
    cyclic faces have opposite orientation while corresponding geometric
    vertices occupy the opposite positions required by OpenFOAM's cyclic
    point correspondence check.
    """
    """
    Construct the cyclic partner face with OpenFOAM-compatible ordering.

    If the A-side face is

        [a0, a1, a1', a0']

    and B is the translated periodic counterpart, with

        b0 = a0 + T
        b1 = a1 + T,

    OpenFOAM's coupled-point check walks the local face using rcIndex(),
    i.e.

        [a0, a0', a1', a1].

    Therefore the B face must be stored as

        [b0, b0', b1', b1].

    This gives the required opposite face orientation while preserving
    the vertex correspondence expected by the cyclic patch machinery.
    """
    ax0, ay0 = points2d[e_a.a]
    ax1, ay1 = points2d[e_a.b]
    target0 = (ax0 + translation[0], ay0 + translation[1])
    target1 = (ax1 + translation[0], ay1 + translation[1])

    bx0, by0 = points2d[e_b.a]
    bx1, by1 = points2d[e_b.b]

    d00 = math.hypot(bx0 - target0[0], by0 - target0[1])
    d01 = math.hypot(bx1 - target0[0], by1 - target0[1])
    if d00 <= d01:
        b0, b1, d0 = e_b.a, e_b.b, d00
    else:
        b0, b1, d0 = e_b.b, e_b.a, d01

    # Check the other endpoint as well.
    bx, by = points2d[b1]
    d1 = math.hypot(bx - target1[0], by - target1[1])
    if max(d0, d1) > tol:
        raise ValueError(
            "Periodic endpoint mismatch: matched face endpoints exceed "
            f"tolerance ({max(d0, d1):.6e} > {tol:.6e})."
        )

    # Reverse orientation relative to A while retaining corresponding
    # translated vertices at opposite cyclic positions.
    # return [b1, b0, b0 + npts, b1 + npts]
    return [b0, b0 + npts, b1 + npts, b1]


def write_mesh(out, points2d, cells, edges, periodic_pairs, tolerance, thickness):
    """
    Construct OpenFOAM faces/owner/neighbour.

    Ordering:
      1. internal side faces
      2. ordinary boundary side faces
      3. periodic side faces, in paired order
      4. front (z=+) faces
      5. back  (z=-) faces

    Cyclic patches are represented as boundary faces, not as fused internal
    faces. This is the normal OpenFOAM representation for cyclic patches.
    """
    npts = len(points2d)

    # Map each edge to its periodic partner, if any.
    periodic_edge_to_patch = {}
    periodic_edge_to_partner = {}
    periodic_meta = []

    for pair in periodic_pairs:
        name_a = pair["name_a"]
        name_b = pair["name_b"]
        matches = pair["matches"]

        for ea, eb in matches.items():
            periodic_edge_to_partner[ea] = eb
            periodic_edge_to_partner[eb] = ea

        periodic_edge_to_patch.update({e: name_a for e in matches})
        periodic_edge_to_patch.update({e: name_b for e in matches.values()})

        # Keep A->B ordering for deterministic cyclic patch faces.
        periodic_meta.append(
            {
                "name_a": name_a,
                "name_b": name_b,
                "a_edges": list(matches.keys()),
                "b_edges": [matches[k] for k in matches],
                "translation": pair["translation"],
            }
        )

    faces = []
    owners = []
    neighbors = []
    face_kind = []  # ("internal"/"patch", patchName)

    # Internal 2-D side faces.  OpenFOAM expects internal faces in
    # upper-triangular addressing order: for each owner cell, the neighbour
    # cell labels must increase monotonically.  The raw edge encounter order
    # from the Gmsh cells does not generally satisfy that requirement, so
    # explicitly sort by (owner, neighbour).
    internal_edges = [e for e in edges if e.neighbor != -1]
    internal_edges.sort(key=lambda e: (e.owner, e.neighbor))

    for e in internal_edges:
        faces.append(side_face(e, npts))
        owners.append(e.owner)
        neighbors.append(e.neighbor)
        face_kind.append(("internal", None))

    n_internal = len(faces)

    # Ordinary boundary side faces, excluding periodic ones.
    boundary_order = []
    grouped = patch_edge_ids(edges)

    # Preserve physical-group insertion order as supplied by Gmsh by using
    # edge encounter order rather than sorting patch names.
    patch_names = []
    seen = set()
    for e in edges:
        if e.neighbor == -1:
            name = e.physical_name or "unnamed"
            if name not in seen:
                patch_names.append(name)
                seen.add(name)

    # Remove periodic groups from ordinary patches; they will be written
    # as explicit cyclic patch pairs below.
    periodic_names = set()
    for p in periodic_meta:
        periodic_names.add(p["name_a"])
        periodic_names.add(p["name_b"])

    ordinary_patch_names = [
        name for name in patch_names if name not in periodic_names
    ]

    patch_ranges = []

    for name in ordinary_patch_names:
        start = len(faces)
        for ei in grouped.get(name, []):
            if ei in periodic_edge_to_partner:
                continue
            e = edges[ei]
            faces.append(side_face(e, npts))
            owners.append(e.owner)
            neighbors.append(-1)
            face_kind.append(("patch", name))
        patch_ranges.append((name, start, len(faces) - start, "patch"))

    # Cyclic A patch and B patch. The two sets are written in corresponding
    # order, so face i on A corresponds to face i on B.
    for p in periodic_meta:
        # Write A using its native outward orientation.  For B, explicitly
        # construct each face from the A->B geometric correspondence.  This
        # matters for OpenFOAM: cyclic patches must be topologically similar
        # and their coupled face vertices must occur in the expected opposite
        # order, not merely have matching face centroids.
        start = len(faces)
        for ea, eb in zip(p["a_edges"], p["b_edges"]):
            e = edges[ea]
            faces.append(side_face(e, npts))
            owners.append(e.owner)
            neighbors.append(-1)
            face_kind.append(("patch", p["name_a"]))
        patch_ranges.append(
            (p["name_a"], start, len(faces) - start, "cyclic")
        )

        start = len(faces)
        for ea, eb in zip(p["a_edges"], p["b_edges"]):
            e_a = edges[ea]
            e_b = edges[eb]
            faces.append(
                periodic_partner_face(
                    e_a, e_b, points2d, npts, p["translation"], tolerance
                )
            )
            owners.append(e_b.owner)
            neighbors.append(-1)
            face_kind.append(("patch", p["name_b"]))
        patch_ranges.append(
            (p["name_b"], start, len(faces) - start, "cyclic")
        )

    # Front/back. Each is one polygon per 2-D cell.
    front_start = len(faces)
    for ci, c in enumerate(cells):
        # Outward +z: CCW as seen from +z.
        faces.append([i + npts for i in c.nodes])
        owners.append(ci)
        neighbors.append(-1)
        face_kind.append(("patch", "front"))

    front_n = len(cells)
    back_start = len(faces)
    for ci, c in enumerate(cells):
        # Outward -z: reverse CCW order.
        faces.append([i for i in reversed(c.nodes)])
        owners.append(ci)
        neighbors.append(-1)
        face_kind.append(("patch", "frontAndBack_tmp"))

    back_n = len(cells)

    patch_ranges.append(("front", front_start, front_n, "empty"))
    patch_ranges.append(("back", back_start, back_n, "empty"))

    # OpenFOAM requires internal faces first.
    if any(neighbors[i] == -1 for i in range(n_internal)):
        raise RuntimeError("Internal face ordering construction failed.")

    write_faces(out, faces)
    write_label_list(out / "owner", "owner", owners)
    write_label_list(
        out / "neighbour",
        "neighbour",
        [n for n in neighbors[:n_internal]],
    )
    write_boundary(out, patch_ranges, periodic_meta)

    return len(faces), n_internal, patch_ranges


def write_faces(out, faces):
    with (out / "faces").open("w") as f:
        f.write(format_header("faceList", "faces"))
        f.write(f"{len(faces)}\n(\n")
        for face in faces:
            f.write(f"    {len(face)}(")
            f.write(" ".join(str(i) for i in face))
            f.write(")\n")
        f.write(")\n")


def write_label_list(out_path, object_name, values):
    with out_path.open("w") as f:
        f.write(format_header("labelList", object_name))
        f.write(f"{len(values)}\n(\n")
        for x in values:
            f.write(f"    {x}\n")
        f.write(")\n")


def write_boundary(out, patch_ranges, periodic_meta):
    """
    Write patch types.

    For translational periodicity, OpenFOAM's `cyclic` patch type is used.
    The actual transform is inferred from the paired geometry, so no
    user-specified transform keyword is needed for the standard translational
    case.
    """
    cyclic_neighbor = {}
    for p in periodic_meta:
        cyclic_neighbor[p["name_a"]] = p["name_b"]
        cyclic_neighbor[p["name_b"]] = p["name_a"]

    with (out / "boundary").open("w") as f:
        f.write(format_header("polyBoundaryMesh", "boundary"))
        f.write(f"{len(patch_ranges)}\n(\n")

        for name, start, nfaces, ptype in patch_ranges:
            f.write(f"    {name}\n")
            f.write("    {\n")
            if ptype == "cyclic":
                f.write("        type            cyclic;\n")
                f.write(
                    f"        neighbourPatch  {cyclic_neighbor[name]};\n"
                )
                pair = next(p for p in periodic_meta
                            if p["name_a"] == name or p["name_b"] == name)
                tx, ty = pair["translation"]
                if name == pair["name_b"]:
                    tx, ty = -tx, -ty
                f.write("        transform       translational;\n")
                f.write(f"        separationVector ({tx:.16g} {ty:.16g} 0);\n")
            elif ptype == "empty":
                f.write("        type            empty;\n")
            else:
                # The physical group names are retained. OpenFOAM field
                # files can assign the actual BC type independently.
                f.write("        type            patch;\n")

            f.write(f"        nFaces         {nfaces};\n")
            f.write(f"        startFace      {start};\n")
            f.write("    }\n")

        f.write(")\n")


def main():
    """
    Example:
    
    """


    ap = argparse.ArgumentParser(
        description="Convert a legacy ASCII Gmsh 2-D mesh to OpenFOAM polyMesh."
    )
    ap.add_argument("msh", type=Path, help="Gmsh v2.x ASCII .msh file")
    ap.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path("constant/polyMesh"),
        help="Output OpenFOAM polyMesh directory",
    )
    ap.add_argument(
        "--thickness",
        type=float,
        default=1.0,
        help="Extrusion thickness in z (default: 1.0)",
    )
    ap.add_argument(
        "--periodic",
        nargs=2,
        action="append",
        metavar=("PATCH_A", "PATCH_B"),
        default=[],
        help="Declare two Gmsh physical line groups as a translational cyclic pair. "
             "Can be supplied multiple times.",
    )
    ap.add_argument(
        "--tolerance",
        type=float,
        default=None,
        help="Periodic midpoint matching tolerance. Default = 1e-6*bbox diagonal.",
    )
    args = ap.parse_args()

    if args.thickness <= 0.0:
        ap.error("--thickness must be positive.")

    if not args.msh.exists():
        ap.error(f"Mesh file does not exist: {args.msh}")

    out = args.output
    out.mkdir(parents=True, exist_ok=True)

    points2d, cells, line_groups = read_gmsh22(args.msh)
    normalize_cells(points2d, cells)
    edges = build_2d_edges(cells, line_groups)

    xmin = min(x for x, _ in points2d)
    xmax = max(x for x, _ in points2d)
    ymin = min(y for _, y in points2d)
    ymax = max(y for _, y in points2d)
    bbox_diag = math.hypot(xmax - xmin, ymax - ymin)

    tolerance = (
        args.tolerance
        if args.tolerance is not None
        else 1e-6 * bbox_diag
    )

    periodic_edge_ids, periodic_pairs = make_periodic_pairs(
        points2d, edges, args.periodic, tolerance
    )

    # Every Gmsh boundary edge must either belong to an ordinary physical
    # group or one of the requested periodic groups.
    for ei, e in enumerate(edges):
        if e.neighbor == -1 and ei in periodic_edge_ids:
            continue
        if e.neighbor == -1 and not e.physical_name:
            e.physical_name = "unnamed"

    write_points(out, points2d, args.thickness)
    nfaces, ninternal, patch_ranges = write_mesh(
        out, points2d, cells, edges, periodic_pairs, tolerance, args.thickness
    )

    print()
    print("Gmsh -> OpenFOAM conversion complete")
    print(f"  input cells       : {len(cells)}")
    print(f"  input nodes       : {len(points2d)}")
    print(f"  2-D unique edges  : {len(edges)}")
    print(f"  OpenFOAM points   : {2 * len(points2d)}")
    print(f"  OpenFOAM faces    : {nfaces}")
    print(f"  internal faces    : {ninternal}")
    print(f"  output            : {out.resolve()}")
    print()
    print("Patches:")
    for name, start, nf, typ in patch_ranges:
        print(f"  {name:24s} {typ:7s} nFaces={nf} startFace={start}")


if __name__ == "__main__":
    main()
