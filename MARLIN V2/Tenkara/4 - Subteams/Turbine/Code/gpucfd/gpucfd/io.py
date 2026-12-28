"""Post-processing: derived fields + legacy-VTK writer (ParaView) + wall data."""
from __future__ import annotations

import numpy as np
import torch


def fields(op, U) -> dict:
    op.rhs(U)                                  # refreshes aux (mu, mut, ...)
    g, a = op.gas, op.aux
    W = a["W"]
    c = torch.sqrt(g.gamma * W[:, 3] / W[:, 0])
    V = torch.sqrt(W[:, 1] ** 2 + W[:, 2] ** 2)
    M = V / c
    T0 = a["T"] * (1 + 0.5 * (g.gamma - 1) * M ** 2)
    p0 = W[:, 3] * (1 + 0.5 * (g.gamma - 1) * M ** 2) ** (g.gamma / (g.gamma - 1))
    f = dict(rho=W[:, 0], u=W[:, 1], v=W[:, 2], p=W[:, 3], k=W[:, 4], omega=W[:, 5],
             T=a["T"], Mach=M, p_total=p0, T_total=T0, mu_t=a["mut"], mu_t_ratio=a["mut"] / a["mu"].clamp(min=1e-30))
    if op.wall_dist is not None:
        f["wall_dist"] = op.wall_dist
    return {k: v.detach().cpu().numpy() for k, v in f.items()}


def write_vtk(path, mesh, cell_fields: dict):
    nc = mesh.nc
    nodes = mesh.nodes
    # recover node connectivity from the mesh object is not stored -> rebuild from edges is overkill;
    # Mesh keeps `cells` for this purpose.
    cells = mesh.cells
    with open(path, "w") as f:
        f.write("# vtk DataFile Version 3.0\ngpucfd\nASCII\nDATASET UNSTRUCTURED_GRID\n")
        f.write(f"POINTS {len(nodes)} double\n")
        np.savetxt(f, np.c_[nodes, np.zeros(len(nodes))], fmt="%.10g")
        nv = np.where(cells[:, 0] == cells[:, 3], 3, 4)
        f.write(f"CELLS {nc} {int((nv + 1).sum())}\n")
        for i in range(nc):
            f.write(f"{nv[i]} " + " ".join(map(str, cells[i, :nv[i]])) + "\n")
        f.write(f"CELL_TYPES {nc}\n")
        f.write("\n".join("5" if n == 3 else "9" for n in nv) + "\n")
        f.write(f"CELL_DATA {nc}\n")
        for name, arr in cell_fields.items():
            f.write(f"SCALARS {name} double 1\nLOOKUP_TABLE default\n")
            np.savetxt(f, np.asarray(arr), fmt="%.8g")
    print(f"[io] wrote {path}")


def wall_data(op, U, group: str):
    """Skin friction / y+ along a wall group (uses the face-gradient viscous flux)."""
    fl = fields(op, U)
    g = next(gd for gd in op.groups if gd["name"] == group)
    fs = g["fs"]
    own = op.owner[fs]
    sl = g["sl"]
    Wb = op.aux["Wb"][sl]
    mu_w = op.gas.mu(Wb[:, 3] / (Wb[:, 0] * op.gas.R))
    # wall shear from first-cell velocity (tangential) / y1
    n = op.n[fs]
    Vt = op.aux["W"][own][:, 1:3]
    Vt = Vt - (Vt * n).sum(-1, keepdim=True) * n
    y1 = g["ctx"].y1
    tau = mu_w * Vt.norm(dim=-1) / y1
    utau = torch.sqrt(tau / Wb[:, 0])
    yplus = Wb[:, 0] * utau * y1 / mu_w
    x = torch.as_tensor(op.mesh.f_xf[fs.start:fs.stop], device=op.device)
    return dict(x=x[:, 0].cpu().numpy(), tau_w=tau.cpu().numpy(), yplus=yplus.cpu().numpy())
