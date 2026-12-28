"""Unstructured 2D mesh (tri/quad) from an ASCII Gmsh 2.2 .msh file.

Builds a face-based finite-volume topology plus *cell-centric padded* arrays
(M = 4 face slots per cell, triangles pad the 4th slot) so that every
cell-sum on the GPU is a deterministic gather (no atomics / index_add_).

Periodic pairs (e.g. periodic_bottom / periodic_top) are matched purely
geometrically (translation estimated from the two groups' centroids), then
*merged into ordinary interior faces*. The flow solver never sees "periodicity";
it only sees a neighbour whose geometric image is shifted by a vector.

Face ordering:  [ interior | periodic | boundary group 0 | boundary group 1 | ... ]
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import KDTree

M_SLOTS = 4


def read_msh2(path: str):
    with open(path) as f:
        lines = [l.strip() for l in f]
    i, names1, names2 = 0, {}, {}
    nodes = ids = None
    tris, quads, segs = [], [], []
    while i < len(lines):
        s = lines[i]
        if s == "$MeshFormat":
            ver, ftype = lines[i + 1].split()[:2]
            if float(ver) >= 4.0 or int(ftype) != 0:
                raise ValueError("Only ASCII Gmsh 2.x .msh is supported (set Mesh.MshFileVersion=2.2, Mesh.Binary=0).")
        elif s == "$PhysicalNames":
            n = int(lines[i + 1])
            for j in range(n):
                dim, tag, name = lines[i + 2 + j].split(None, 2)
                (names1 if int(dim) == 1 else names2)[int(tag)] = name.strip('"')
        elif s == "$Nodes":
            n = int(lines[i + 1])
            arr = np.array([l.split() for l in lines[i + 2:i + 2 + n]], dtype=float)
            ids = arr[:, 0].astype(np.int64)
            nodes = arr[:, 1:3]
        elif s == "$Elements":
            n = int(lines[i + 1])
            for l in lines[i + 2:i + 2 + n]:
                p = l.split()
                t, nt = int(p[1]), int(p[2])
                phys = int(p[3]) if nt > 0 else 0
                nn = {1: 2, 2: 3, 3: 4}.get(t)
                if nn is None:
                    continue
                nd = [int(v) for v in p[3 + nt:3 + nt + nn]]
                if t == 1:
                    segs.append(nd + [phys])
                elif t == 2:
                    tris.append(nd)
                else:
                    quads.append(nd)
        i += 1
    remap = np.full(ids.max() + 1, -1, dtype=np.int64)
    remap[ids] = np.arange(len(ids))
    tris = remap[np.array(tris, dtype=np.int64).reshape(-1, 3)]
    quads = remap[np.array(quads, dtype=np.int64).reshape(-1, 4)]
    segs = np.array(segs, dtype=np.int64).reshape(-1, 3)
    segs[:, :2] = remap[segs[:, :2]]
    return nodes, tris, quads, segs, names1


@dataclass
class BoundaryGroup:
    name: str
    tag: int
    start: int   # absolute face index
    end: int


@dataclass
class Mesh:
    nodes: np.ndarray
    cells: np.ndarray               # [nc,4] node ids (tri repeats first node)
    nc: int
    nf: int
    nfi: int                       # faces [0,nfi) are interior (incl. periodic)
    xc: np.ndarray                 # [nc,2] centroids
    vol: np.ndarray                # [nc]
    f_owner: np.ndarray            # [nf]
    f_nbr: np.ndarray              # [nf] (-1 on boundary)
    f_oslot: np.ndarray
    f_nslot: np.ndarray
    f_n: np.ndarray                # [nf,2] unit normal, owner -> neighbour / outward
    f_S: np.ndarray               # [nf]
    f_xf: np.ndarray               # [nf,2] face centre (owner side)
    f_shift: np.ndarray            # [nf,2] image shift applied to neighbour centroid
    f_p0: np.ndarray              # [nf,2] face end points (for wall distance)
    f_p1: np.ndarray
    cf: np.ndarray                 # [nc,M] face id (nf = pad)
    csign: np.ndarray              # [nc,M] +1 owner, -1 neighbour, 0 pad
    nbr_ext: np.ndarray            # [nc,M] index into [cells | boundary faces]
    cell_dx: np.ndarray            # [nc,M,2] face-centre - cell-centre
    lsq_dx: np.ndarray             # [nc,M,2] neighbour-image (or bnd face) - cell-centre
    groups: list = field(default_factory=list)
    periodic_translations: dict = field(default_factory=dict)

    # ------------------------------------------------------------------
    @classmethod
    def from_msh(cls, path, periodic=(("periodic_bottom", "periodic_top"),), verbose=True):
        nodes, tris, quads, segs, names1 = read_msh2(path)
        tag_of = {v: k for k, v in names1.items()}
        nn = len(nodes)

        tri4 = np.concatenate([tris, tris[:, :1]], axis=1) if len(tris) else np.zeros((0, 4), np.int64)
        cn4 = np.concatenate([tri4, quads], axis=0)
        nc = len(cn4)
        is_tri = cn4[:, 0] == cn4[:, 3]

        def shoelace(cn):
            X, Y = nodes[cn, 0], nodes[cn, 1]
            Xn, Yn = np.roll(X, -1, 1), np.roll(Y, -1, 1)
            cr = X * Yn - Xn * Y
            return X, Y, Xn, Yn, cr, 0.5 * cr.sum(1)
        *_, A = shoelace(cn4)
        neg = A < 0
        cn4[neg & ~is_tri] = cn4[neg & ~is_tri][:, [0, 3, 2, 1]]
        cn4[neg & is_tri] = cn4[neg & is_tri][:, [0, 2, 1, 0]]
        X, Y, Xn, Yn, cr, A = shoelace(cn4)
        xc = np.stack([((X + Xn) * cr).sum(1), ((Y + Yn) * cr).sum(1)], 1) / (6.0 * A[:, None])
        vol = A

        # ---- edges ----
        n0, n1 = cn4, np.roll(cn4, -1, 1)
        valid = n0 != n1
        cid = np.broadcast_to(np.arange(nc)[:, None], (nc, 4))[valid]
        slot = np.broadcast_to(np.arange(4)[None, :], (nc, 4))[valid]
        e0, e1 = n0[valid], n1[valid]
        key = np.minimum(e0, e1) * nn + np.maximum(e0, e1)
        ukey, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
        if cnt.max() > 2:
            raise ValueError("Non-manifold mesh: an edge is shared by >2 cells.")
        order = np.argsort(inv, kind="stable")
        starts = np.concatenate([[0], np.cumsum(cnt)[:-1]])
        first = order[starts]
        second = np.where(cnt == 2, order[np.minimum(starts + 1, len(order) - 1)], -1)
        ne = len(ukey)

        p0, p1 = nodes[e0[first]], nodes[e1[first]]
        d = p1 - p0
        eS = np.linalg.norm(d, axis=1)
        eN = np.stack([d[:, 1], -d[:, 0]], 1) / eS[:, None]    # outward for CCW owner
        eXf = 0.5 * (p0 + p1)
        eOwner, eOslot = cid[first], slot[first]
        eNbr = np.where(second >= 0, cid[np.maximum(second, 0)], -1)
        eNslot = np.where(second >= 0, slot[np.maximum(second, 0)], -1)

        # ---- boundary tags ----
        etag = np.full(ne, -1, dtype=np.int64)
        lk = np.minimum(segs[:, 0], segs[:, 1]) * nn + np.maximum(segs[:, 0], segs[:, 1])
        idx = np.searchsorted(ukey, lk)
        idx = np.minimum(idx, ne - 1)
        ok = (ukey[idx] == lk) & (cnt[idx] == 1)
        etag[idx[ok]] = segs[ok, 2]
        bmask = cnt == 1
        if np.any(bmask & (etag < 0)):
            raise ValueError(f"{int((bmask & (etag < 0)).sum())} boundary edges have no physical group.")

        # ---- periodic merging ----
        f_shift_e = np.zeros((ne, 2))
        e_nbr_over = eNbr.copy()
        e_nslot_over = eNslot.copy()
        dead = np.zeros(ne, bool)
        periodic_edges = []
        top_edge_of = {}
        trans = {}
        for bn, tn in periodic:
            if bn not in tag_of or tn not in tag_of:
                continue
            ib = np.where(etag == tag_of[bn])[0]
            it = np.where(etag == tag_of[tn])[0]
            if len(ib) != len(it):
                raise ValueError(f"Periodic groups {bn}/{tn} have different edge counts ({len(ib)} vs {len(it)}).")
            T = eXf[it].mean(0) - eXf[ib].mean(0)
            dist, j = KDTree(eXf[it]).query(eXf[ib] + T)
            if len(set(j.tolist())) != len(it) or dist.max() > 0.25 * eS[ib].min():
                raise ValueError(f"Could not match {bn} -> {tn} by translation {T} (max mismatch {dist.max():.3e}).")
            itm = it[j]
            e_nbr_over[ib] = eOwner[itm]
            e_nslot_over[ib] = eOslot[itm]
            f_shift_e[ib] = -T
            dead[itm] = True
            etag[ib] = -2
            etag[itm] = -3
            periodic_edges.append(ib)
            for a, b in zip(ib, itm):
                top_edge_of[a] = b
            trans[(bn, tn)] = T

        interior_e = np.where(cnt == 2)[0]
        per_e = np.concatenate(periodic_edges) if periodic_edges else np.zeros(0, np.int64)
        groups, bnd_e = [], []
        pos = len(interior_e) + len(per_e)
        for tag in sorted(set(etag[etag >= 0].tolist())):
            ee = np.where(etag == tag)[0]
            groups.append(BoundaryGroup(names1.get(tag, f"tag{tag}"), tag, pos, pos + len(ee)))
            bnd_e.append(ee)
            pos += len(ee)
        fe = np.concatenate([interior_e, per_e] + bnd_e).astype(np.int64)
        nf, nfi = len(fe), len(interior_e) + len(per_e)

        f_owner, f_oslot = eOwner[fe], eOslot[fe]
        f_nbr = e_nbr_over[fe].copy()
        f_nslot = e_nslot_over[fe].copy()
        f_nbr[nfi:] = -1
        f_nslot[nfi:] = -1
        f_shift = f_shift_e[fe]

        efid = np.full(ne, -1, dtype=np.int64)
        efid[fe] = np.arange(nf)
        for a, b in top_edge_of.items():
            efid[b] = efid[a]

        # ---- cell-centric padded arrays ----
        cf = np.full((nc, M_SLOTS), nf, dtype=np.int64)
        csign = np.zeros((nc, M_SLOTS), dtype=np.int64)
        nbr_ext = np.broadcast_to(np.arange(nc)[:, None], (nc, M_SLOTS)).copy()
        cell_dx = np.zeros((nc, M_SLOTS, 2))
        lsq_dx = np.zeros((nc, M_SLOTS, 2))
        fv = efid[inv]                                    # face of each valid entry
        is_owner = (f_owner[fv] == cid) & (f_oslot[fv] == slot)
        sign = np.where(is_owner, 1, -1)
        cf[cid, slot] = fv
        csign[cid, slot] = sign
        mid = 0.5 * (nodes[e0] + nodes[e1])
        cdx = mid - xc[cid]
        cell_dx[cid, slot] = cdx
        interior_entry = fv < nfi
        other = np.where(is_owner, f_nbr[fv], f_owner[fv])
        img_shift = np.where(is_owner[:, None], f_shift[fv], -f_shift[fv])
        nb_vec = np.where(interior_entry[:, None],
                          xc[np.maximum(other, 0)] + img_shift - xc[cid], cdx)
        lsq_dx[cid, slot] = nb_vec
        nbr_ext[cid, slot] = np.where(interior_entry, np.maximum(other, 0), nc + (fv - nfi))

        mesh = cls(
            nodes=nodes, cells=cn4, nc=nc, nf=nf, nfi=nfi, xc=xc, vol=vol,
            f_owner=f_owner, f_nbr=f_nbr, f_oslot=f_oslot, f_nslot=f_nslot,
            f_n=eN[fe], f_S=eS[fe], f_xf=eXf[fe], f_shift=f_shift,
            f_p0=p0[fe], f_p1=p1[fe],
            cf=cf, csign=csign, nbr_ext=nbr_ext, cell_dx=cell_dx, lsq_dx=lsq_dx,
            groups=groups, periodic_translations=trans,
        )
        if verbose:
            print(mesh.summary())
        return mesh

    # ------------------------------------------------------------------
    def summary(self) -> str:
        ntri = int((self.csign != 0).sum(1).__eq__(3).sum())
        s = [f"[mesh] {self.nc} cells ({ntri} tri, {self.nc - ntri} quad), {self.nf} faces "
             f"({self.nfi} interior incl. periodic)"]
        for g in self.groups:
            s.append(f"       boundary '{g.name}': {g.end - g.start} faces")
        for k, T in self.periodic_translations.items():
            s.append(f"       periodic {k[0]} -> {k[1]}: translation = ({T[0]:.6g}, {T[1]:.6g})")
        return "\n".join(s)

    def group(self, name: str) -> BoundaryGroup:
        for g in self.groups:
            if g.name == name:
                return g
        raise KeyError(f"No boundary group '{name}'. Available: {[g.name for g in self.groups]}")

    def closure_error(self) -> float:
        """max |sum_f S n| / sum_f S over cells -- must be ~0 for a valid mesh."""
        sgn = self.csign.astype(float)
        fid = np.minimum(self.cf, self.nf - 1)
        Sn = (self.f_S[:, None] * self.f_n)[fid] * sgn[..., None]
        return float(np.abs(Sn.sum(1)).max() / (self.f_S.max()))
