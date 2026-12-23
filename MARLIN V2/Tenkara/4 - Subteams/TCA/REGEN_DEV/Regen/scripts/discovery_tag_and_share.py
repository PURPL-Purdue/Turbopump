# Python Script, API Version = V261
"""
Headless ANSYS Discovery script:
  1. Uses the STEP assembly opened via `--open <step>`
  2. Runs Share Topology so touching solid-fluid faces become conformal
  3. Matches every external boundary face from the JSON manifest (by 3D bounding
     box + area, which is invariant to NURBS UV parameterization) -> creates
     native Named Selections
  4. Saves the native Discovery .dsco file ready for Fluent Meshing

Manifest path is read from environment variable REGEN_CAD_MANIFEST
(default: output/regen_face_tags.json).
"""
from __future__ import print_function
import json
import math
import os
import traceback
from System.Collections.Generic import List

DEFAULT_MANIFEST = os.path.join("output", "_cad_tmp", "regen_face_tags.json")


def walk_bodies(part, prefix=""):
    """Yield (body, owner_name) recursively across a part and all child components."""
    for b in part.Bodies:
        yield b, (prefix or part.GetName())
    for comp in part.Components:
        cname = comp.GetName()
        for b, owner in walk_bodies(comp.Content, cname):
            yield b, owner


def face_bbox(face):
    """Return ((minX, minY, minZ), (maxX, maxY, maxZ)) in metres for a Discovery face."""
    box = face.Shape.GetBoundingBox(Matrix.Identity)
    lo = (box.MinCorner.X, box.MinCorner.Y, box.MinCorner.Z)
    hi = (box.MaxCorner.X, box.MaxCorner.Y, box.MaxCorner.Z)
    return lo, hi


def bbox_error(lo, hi, t_lo, t_hi):
    """Euclidean distance between two 3D bounding boxes (min and max corners) in metres."""
    s = 0.0
    for a, b in zip(lo, t_lo):
        s += (a - b) ** 2
    for a, b in zip(hi, t_hi):
        s += (a - b) ** 2
    return math.sqrt(s)


def run():
    manifest_path = os.environ.get("REGEN_CAD_MANIFEST", DEFAULT_MANIFEST)
    log_path = os.path.join(os.path.dirname(manifest_path), "discovery_tag.log")
    log_lines = []

    def log(msg):
        s = str(msg)
        log_lines.append(s)
        print(s)
        try:
            with open(log_path, "w") as lf:
                lf.write("\n".join(log_lines) + "\n")
        except Exception:
            pass

    log("Script started; reading manifest: " + manifest_path)

    try:
        with open(manifest_path, "r") as f:
            manifest = json.load(f)

        step_file = str(manifest["step_file"])
        dsco_file = str(manifest["dsco_file"])
        if "log_file" in manifest:
            log_path = str(manifest["log_file"])

        log("Manifest: " + manifest_path)
        log("STEP:     " + step_file)
        log("DSCO:     " + dsco_file)

        root = GetRootPart()
        body_pairs = list(walk_bodies(root))
        log("Bodies loaded via --open: {0}".format(len(body_pairs)))
        for b, owner in body_pairs:
            log("  body='{0}' owner='{1}' faces={2}".format(
                b.GetName(), owner, len(list(b.Faces))
            ))

        if not body_pairs:
            raise RuntimeError("No bodies loaded! Launch Discovery with --open <step_file>.")

        # Ensure body names match their component names ("solid", "fluid")
        for b, owner in body_pairs:
            if b.GetName().lower() in ("solid", "body", "") and owner.lower() in ("solid", "fluid"):
                try:
                    b.SetName(owner)
                except Exception:
                    pass

        # Run Share Topology BEFORE tagging external faces so Named Selections
        # attach to the final post-share topology.
        log("Running Share Topology...")
        options = ShareTopologyOptions()
        share_res = ShareTopology.FindAndFix(options)
        log("ShareTopology.FindAndFix: Success={0}".format(getattr(share_res, "Success", "?")))

        # Re-walk bodies after Share Topology
        body_pairs = list(walk_bodies(root))
        all_faces = []
        for b, owner in body_pairs:
            bname = b.GetName()
            for face in b.Faces:
                lo, hi = face_bbox(face)
                pt = face.EvalMid().Point
                area = float(face.Area)
                all_faces.append((bname, owner, face, lo, hi, (pt.X, pt.Y, pt.Z), area))
        log("Post-share face count: {0}".format(len(all_faces)))

        # Match every manifest face by 3D bounding box (+ relative area check)
        ns_groups = {}
        used_faces = set()
        for idx, entry in enumerate(manifest["faces"]):
            want_body = str(entry["body"])
            ns_name = str(entry["name"])
            use_bbox = "bbox_min_m" in entry and "bbox_max_m" in entry
            t_area = float(entry.get("area_m2", 0.0))

            best = None
            best_score = 1e9
            best_geom_err = 1e9

            for f_i, (bname, owner, face, lo, hi, mid, area) in enumerate(all_faces):
                if want_body.lower() not in (bname.lower(), owner.lower()):
                    continue
                if use_bbox:
                    geom_err = bbox_error(lo, hi, entry["bbox_min_m"], entry["bbox_max_m"])
                else:
                    tx, ty, tz = entry["center_m"]
                    geom_err = math.sqrt((mid[0] - tx) ** 2 + (mid[1] - ty) ** 2 + (mid[2] - tz) ** 2)

                area_rel = abs(area - t_area) / max(t_area, 1e-12) if t_area > 0 else 0.0
                # Combine geometric error (m) with area tiebreaker so smaller offset faces
                # (e.g. channel floor/roof) cannot beat larger outer walls
                score = geom_err + 1e-2 * area_rel
                if score < best_score:
                    best_score = score
                    best_geom_err = geom_err
                    best = (f_i, face, area_rel)

            if best is None or best_geom_err > 2.5e-3:
                raise RuntimeError(
                    "Could not match face #{0} '{1}' (body='{2}'); best_err={3:.6f} m".format(
                        idx, ns_name, want_body, best_geom_err
                    )
                )

            f_i, face, area_rel = best
            if f_i in used_faces:
                raise RuntimeError(
                    "Face index {0} matched more than once (duplicate match for '{1}')".format(
                        f_i, ns_name
                    )
                )
            used_faces.add(f_i)
            log("  Matched '{0}' ({1}) -> bbox_err={2:.3e} m, area_rel={3:.3e}".format(
                ns_name, want_body, best_geom_err, area_rel
            ))
            ns_groups.setdefault(ns_name, []).append(face)

        # Verify every post-share face is accounted for (tagged exterior + shared channel interface)
        if "expected_interface_faces" in manifest:
            expected_iface = int(manifest["expected_interface_faces"])
            expected_total = len(used_faces) + expected_iface
            if len(all_faces) != expected_total:
                raise RuntimeError(
                    "Post-share face count mismatch: Discovery has {0} faces, expected {1} "
                    "({2} tagged + {3} shared interface). A face may have split and gone untagged.".format(
                        len(all_faces), expected_total, len(used_faces), expected_iface
                    )
                )
            log("Verified post-share face accounting: {0} tagged + {1} shared interface = {2} total".format(
                len(used_faces), expected_iface, len(all_faces)
            ))

        # Create Named Selections (in deterministic sorted order)
        for ns_name in sorted(ns_groups.keys()):
            face_list = ns_groups[ns_name]
            sel = Selection.Create(face_list)
            res = NamedSelection.Create(sel, Selection.Empty())
            if hasattr(res, "CreatedNamedSelection") and res.CreatedNamedSelection is not None:
                res.CreatedNamedSelection.SetName(ns_name)
            else:
                NamedSelection.Rename("Group1", ns_name)
            log("  Created Named Selection '{0}' ({1} face(s))".format(ns_name, len(face_list)))

        # Save native .dsco
        if os.path.exists(dsco_file):
            os.remove(dsco_file)
        log("Saving DSCO: " + dsco_file)
        DocumentSave.Execute(dsco_file)
        log("SUCCESS: saved " + dsco_file)

    except Exception:
        log("ERROR:\n" + traceback.format_exc())
        raise
    finally:
        with open(log_path, "w") as lf:
            lf.write("\n".join(log_lines) + "\n")


run()
