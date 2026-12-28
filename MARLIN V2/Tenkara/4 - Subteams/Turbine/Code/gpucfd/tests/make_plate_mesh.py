"""Pure-numpy generator of a Gmsh-2.2 .msh test case (no gmsh needed):
a flat plate at mid-height of a channel whose top/bottom are periodic
(groups 'periodic_bottom'/'periodic_top'), with inlet/outlet/wall groups and a
mix of quads (near the wall) and triangles (away from it) to exercise the mixed-cell paths."""
import numpy as np


def geometric(n, first, total):
    lo, hi = 1.0001, 3.0
    for _ in range(100):
        r = 0.5 * (lo + hi)
        s = first * (r ** n - 1) / (r - 1)
        lo, hi = (r, hi) if s < total else (lo, r)
    d = first * r ** np.arange(n)
    return np.concatenate([[0], np.cumsum(d)]) * total / d.sum()


def make_plate_mesh(path, L=1.0, H=0.2, x_up=0.2, x_down=0.5, nx_up=16, nx_plate=60, nx_down=24,
                    ny=40, first=5e-6, mixed=True):
    xs_up = -x_up * (1 - np.linspace(0, 1, nx_up + 1) ** 1.0)[::-1] * 0 + np.linspace(-x_up, 0, nx_up + 1)
    t = np.linspace(0, 1, nx_plate + 1)
    xs_pl = L * (0.5 * (1 - np.cos(np.pi * t)) * 0.5 + 0.5 * t)
    xs_dn = L + np.linspace(0, x_down, nx_down + 1) ** 1 * 1.0
    xs = np.concatenate([xs_up[:-1], xs_pl[:-1], xs_dn])
    iLE, iTE = nx_up, nx_up + nx_plate
    nxn = len(xs)
    yy = geometric(ny, first, H / 2)           # distance from plate, 0..H/2

    nodes, nid = [], {}
    def node(key, x, y):
        if key not in nid:
            nid[key] = len(nodes)
            nodes.append((x, y))
        return nid[key]
    def N(half, i, j):
        on_plate = iLE < i < iTE
        if j == 0 and not on_plate:
            return node(("mid", i), xs[i], H / 2)
        y = H / 2 - yy[j] if half == 0 else H / 2 + yy[j]
        return node((half, i, j), xs[i], y)

    quads, tris = [], []
    for half in (0, 1):
        for i in range(nxn - 1):
            for j in range(ny):
                q = [N(half, i, j), N(half, i + 1, j), N(half, i + 1, j + 1), N(half, i, j + 1)]
                if mixed and j > 12 and (i + j) % 3 == 0:
                    tris.append([q[0], q[1], q[2]]); tris.append([q[0], q[2], q[3]])
                else:
                    quads.append(q)
    lines = []   # (n0, n1, phys)
    for half in (0, 1):
        for j in range(ny):
            lines.append((N(half, 0, j), N(half, 0, j + 1), 1))
            lines.append((N(half, nxn - 1, j), N(half, nxn - 1, j + 1), 2))
        for i in range(nxn - 1):
            lines.append((N(half, i, ny), N(half, i + 1, ny), 3 if half == 0 else 4))
            if iLE <= i < iTE:
                lines.append((N(half, i, 0), N(half, i + 1, 0), 5))
    with open(path, "w") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n6\n")
        for d, t_, n in [(1, 1, "inlet"), (1, 2, "outlet"), (1, 3, "periodic_bottom"),
                         (1, 4, "periodic_top"), (1, 5, "wall"), (2, 6, "fluid")]:
            f.write(f'{d} {t_} "{n}"\n')
        f.write("$EndPhysicalNames\n$Nodes\n%d\n" % len(nodes))
        for k, (x, y) in enumerate(nodes):
            f.write(f"{k+1} {x:.16g} {y:.16g} 0\n")
        f.write("$EndNodes\n$Elements\n%d\n" % (len(lines) + len(tris) + len(quads)))
        e = 1
        for a, b, ph in lines:
            f.write(f"{e} 1 2 {ph} {ph} {a+1} {b+1}\n"); e += 1
        for t_ in tris:
            f.write(f"{e} 2 2 6 1 " + " ".join(str(v + 1) for v in t_) + "\n"); e += 1
        for q in quads:
            f.write(f"{e} 3 2 6 1 " + " ".join(str(v + 1) for v in q) + "\n"); e += 1
        f.write("$EndElements\n")
    return path


if __name__ == "__main__":
    print(make_plate_mesh("plate.msh"))
