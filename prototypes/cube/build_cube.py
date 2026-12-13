#!/usr/bin/env python3
"""6-helix-bundle (6HB) cube with interleaved vertex backbones.

- 12 edges, each a 6HB; hexagonal bundle radius ~2.3 nm.
- Edge frames use the empirically calibrated scadnano rotation
  R = Ry(yaw) Rx(-pitch) Rz(roll) (local z is the helix axis).
- Intra-edge staples are anti-parallel U-staples on each adjacent helix
  pair, tiled into segments; pair phase k%2 alternates which half of the
  segments a pair covers, so every helix is covered exactly once.
- Terminal 8 bases of each helix are left free of intra staples. Where a
  vertex brings helices of adjacent edges within ~2.6 nm, a *vertex
  linker strand* binds the two terminal 8-nt domains and is oriented so
  the chain is 5'->3' continuous through the vertex.
- Series: --size 8|16|32 (nm edge). M13 scaffold; unused bases loop out.
"""
import argparse
from pathlib import Path

import numpy as np
import scadnano as sc
from scipy.optimize import minimize

REPO = Path(__file__).parent
RADIUS = 2.3
VSTEP = 0.34
TERM = 8
SCAF_SEQ = sc.m13()

EDGES = [
    (0, 1), (0, 2), (0, 4),
    (7, 6), (7, 5), (7, 3),
    (1, 3), (1, 5),
    (2, 3), (2, 6),
    (4, 5), (4, 6),
]
VERT = np.array([((i & 4) >> 2, (i & 2) >> 1, i & 1) for i in range(8)], dtype=float)
START_VERTEX = {}


def rot_y(a):
    c, s = np.cos(np.deg2rad(a)), np.sin(np.deg2rad(a))
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def rot_x(a):
    c, s = np.cos(np.deg2rad(a)), np.sin(np.deg2rad(a))
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def rot_z(a):
    c, s = np.cos(np.deg2rad(a)), np.sin(np.deg2rad(a))
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def edge_frame(e, roll, L):
    v0, v1 = VERT[EDGES[e][0]], VERT[EDGES[e][1]]
    c = (v0 + v1) / 2 * L
    d = (v1 - v0) / np.linalg.norm(v1 - v0)
    pitch = np.rad2deg(np.arcsin(np.clip(d[1], -1, 1)))
    cp = np.cos(np.deg2rad(pitch))
    yaw = np.rad2deg(np.arctan2(d[0], d[2])) if abs(cp) > 1e-6 else 0.0
    R = rot_y(yaw) @ rot_x(-pitch) @ rot_z(roll)
    # groups are positioned at the start of the local z axis: the corner
    # v0 minus the radial offset frame (local z = 0).
    origin = c - R @ np.array([0.0, 0.0, L / 2])
    return origin, R, (yaw, pitch, roll)


def hex_offsets():
    ang = np.deg2rad(60 * np.arange(6))
    return np.stack([RADIUS * np.cos(ang), RADIUS * np.sin(ang), np.zeros(6)], axis=1)


def endpoint_world(e, roll, L, k, side):
    c, R, _ = edge_frame(e, roll, L)
    off = hex_offsets()[k]
    z = 0.0 if side == 0 else L
    return c + R @ (off + np.array([0, 0, z]))


def build_trails():
    """order edges into trails of vertex-adjacent edges; set START_VERTEX.

    Greedy: after a dead end, jump to the closest unused edge endpoint."""
    unused = set(range(len(EDGES)))
    trails = []
    START_VERTEX.clear()
    pos = VERT.copy()
    cur = None
    trail = []
    while unused:
        if cur is None:
            e = next(iter(unused))
            trail = [e]
        else:
            adj = [x for x in unused if cur in EDGES[x]]
            if adj:
                e = adj[0]
            else:
                # nearest endpoint to current vertex among unused edges
                def d2(x):
                    a, b = EDGES[x]
                    return min((pos[a] - pos[cur]) @ (pos[a] - pos[cur]),
                               (pos[b] - pos[cur]) @ (pos[b] - pos[cur]))
                e = min(unused, key=d2)
                trail.append(e)
                trails.append(trail[:-1]) if False else None
        unused.remove(e)
        if e not in trail:
            trail.append(e)
        cur = EDGES[e][0] if EDGES[e][1] == cur else EDGES[e][1]
        if len(trail) > 1 and trail[-1] != trail[-2] and e in trail[:-1]:
            pass
        # start new trail if next step will not be contiguous
        if not any(cur in EDGES[x] for x in unused):
            if trail:
                trails.append(trail)
                trail = []
                cur = None
    if trail:
        trails.append(trail)
    for trail in trails:
        if len(trail) == 1:
            START_VERTEX[trail[0]] = EDGES[trail[0]][0]
            continue
        vs = EDGES[trail[0]]
        shared = set(vs) & set(EDGES[trail[1]])
        v_shared = next(iter(shared))
        START_VERTEX[trail[0]] = v_shared
        prev = v_shared
        for idx in range(1, len(trail)):
            e = trail[idx]
            a, b = EDGES[e]
            START_VERTEX[e] = prev
            prev = b if a == prev else a
    return trails


def _link_strand(d_first, d_second, dist_nm):
    return sc.Strand(domains=[d_first, d_second])


def scaffold_forward(e, k):
    sv = START_VERTEX[e]
    fst = (EDGES[e][0] == sv)
    return (k % 2 == 0) == fst


def q_first(e, k, v):
    side = 0 if EDGES[e][0] == v else 1
    return scaffold_forward(e, k) == (side == 0)


def main(size=8.0, vertex_staples=True, outtag=None, seed=42):
    L = size
    bases = int(round(L / VSTEP))
    tag = outtag or f"cube{int(size)}"
    trails = build_trails()
    print("scaffold trails:", trails)
    incident = {}
    for e, (a, b) in enumerate(EDGES):
        incident.setdefault(a, []).append(e)
        incident.setdefault(b, []).append(e)

    def vp(e, f, v, rr):
        sa = 0 if EDGES[e][0] == v else 1
        sb = 0 if EDGES[f][0] == v else 1
        A = np.array([endpoint_world(e, rr[e], L, k, sa) for k in range(6)])
        B = np.array([endpoint_world(f, rr[f], L, k, sb) for k in range(6)])
        return np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2), sa, sb

    def cost(rv):
        rr = dict(zip(range(12), rv))
        tot = 0.0
        for v, es in incident.items():
            for i in range(3):
                for j in range(i + 1, 3):
                    e, f = es[i], es[j]
                    d, _, _ = vp(e, f, v, rr)
                    mask = np.array([[q_first(e, ka, v) != q_first(f, kb, v)
                                      for kb in range(6)] for ka in range(6)])
                    good = mask & (d >= 0.45) & (d <= 1.6)
                    dd = np.where(good, d, 10.0)
                    tot += np.sort(dd.ravel())[:3].sum()
        return tot

    rng = np.random.default_rng(seed)
    x0 = rng.uniform(0, 60, 12)
    res = minimize(cost, x0, method="Nelder-Mead",
                   options=dict(maxiter=6000, xatol=0.5, fatol=0.1))
    rolls = dict(zip(range(12), res.x))
    print("vertex proximity cost:", round(cost(x0), 1), "->", round(res.fun, 1))

    # groups/helices
    groups, helices = {}, []
    for e in range(12):
        c, R, (yaw, pitch, roll) = edge_frame(e, rolls[e], L)
        name = f"edge{e}"
        groups[name] = sc.HelixGroup(
            position=sc.Position3D(x=float(c[0]), y=float(c[1]), z=float(c[2])),
            yaw=float(yaw), pitch=float(pitch), roll=float(roll), grid=sc.Grid.none)
        for k in range(6):
            off = hex_offsets()[k]
            helices.append(sc.Helix(max_offset=bases, group=name,
                                    position=sc.Position3D(x=float(off[0]),
                                                           y=float(off[1]),
                                                           z=float(off[2]))))
    # scaffold: 6-domain serpentine per edge along trails. Unused M13
    # bases are allocated as loop-outs between trails so routing jumps
    # aren't bare backbone bonds tens of nm long.
    n_jumps = max(1, len(trails) - 1)
    total_scaffold_bases = 12 * 6 * bases
    leftover = max(0, len(SCAF_SEQ) - total_scaffold_bases)
    loop_len = min(4, leftover // (n_jumps + 1)) if n_jumps else 0
    parts = []
    for ti, trail in enumerate(trails):
        if ti > 0:
            parts.append(sc.Loopout(length=loop_len))
        for e in trail:
            sv = START_VERTEX[e]
            for k in range(6):
                f = (k % 2 == 0) == (EDGES[e][0] == sv)
                parts.append(sc.Domain(helix=e * 6 + k, forward=f, start=0, end=bases))
    scaf = sc.Strand(domains=parts, color=sc.default_scaffold_color, is_scaffold=True)

    # intra-edge U-staples, phase-tiled segments in the central region
    inner_lo, inner_hi = TERM, bases - TERM
    span = inner_hi - inner_lo
    if span < 12:
        nseg = 1  # 8-nm cube: only even pairs cover the short central segment
    elif span <= 32:
        nseg = 2
    elif span <= 64:
        nseg = 4
    else:
        nseg = 8
    bounds = [inner_lo + round(i * span / nseg) for i in range(nseg + 1)]
    staples = []
    for e in range(12):
        for k in range(6):
            phase = k % 2
            for seg in range(nseg):
                if seg % 2 != phase:
                    continue
                lo, hi = bounds[seg], bounds[seg + 1]
                if hi - lo < 4:
                    continue
                ha, hb = e * 6 + k, e * 6 + ((k + 1) % 6)
                da = sc.Domain(helix=ha, forward=not scaffold_forward(e, k),
                               start=lo, end=hi)
                db = sc.Domain(helix=hb, forward=not scaffold_forward(e, (k + 1) % 6),
                               start=lo, end=hi)
                staples.append(sc.Strand(domains=[da, db]))

    # vertex links
    link_info = []
    if vertex_staples:
        for v, es in incident.items():
            used_v = {e: set() for e in es}
            for i in range(3):
                for j in range(i + 1, 3):
                    e, f = es[i], es[j]
                    d, sa, sb = vp(e, f, v, rolls)
                    cand = []
                    for ka in range(6):
                        for kb in range(6):
                            if q_first(e, ka, v) == q_first(f, kb, v):
                                continue  # would need a parallel/impossible chain
                            cand.append((d[ka, kb], ka, kb))
                    cand.sort()
                    for dist, ka, kb in cand:
                        if dist < 0.4 or dist > 1.6 or ka in used_v[e] or kb in used_v[f]:
                            continue
                        used_v[e].add(ka)
                        used_v[f].add(kb)
                        va_first = q_first(e, ka, v)
                        if va_first:
                            # A first: A 3' at vertex, B 5' at vertex
                            fa, fb = (sa == 1), (sb == 0)
                            da = sc.Domain(helix=e * 6 + ka, forward=fa,
                                           start=(bases - TERM if sa == 1 else 0),
                                           end=(bases if sa == 1 else TERM))
                            db = sc.Domain(helix=f * 6 + kb, forward=fb,
                                           start=(bases - TERM if sb == 1 else 0),
                                           end=(bases if sb == 1 else TERM))
                            staples.append(_link_strand(da, db, dist))
                        else:
                            # B first
                            fb, fa = (sb == 1), (sa == 0)
                            db = sc.Domain(helix=f * 6 + kb, forward=fb,
                                           start=(bases - TERM if sb == 1 else 0),
                                           end=(bases if sb == 1 else TERM))
                            da = sc.Domain(helix=e * 6 + ka, forward=fa,
                                           start=(bases - TERM if sa == 1 else 0),
                                           end=(bases if sa == 1 else TERM))
                            staples.append(_link_strand(db, da, dist))
                        link_info.append((v, e, f, ka, kb, float(dist)))
    print(f"staples: {len(staples)} ({len(link_info)} vertex links, "
          f"min link distance {min([x[5] for x in link_info], default=0):.1f} nm)")

    design = sc.Design(helices=helices, groups=groups,
                       strands=[scaf] + staples,
                       geometry=sc.Geometry(rise_per_base_pair=0.34))
    design.assign_dna(scaf, SCAF_SEQ)
    # assign_dna fills loop-outs with wildcards; set the vertex-linker
    # bridges to actual poly-T so oxDNA export has valid bases.
    for st in design.strands:
        if st.is_scaffold:
            continue
        for part in st.domains:
            if isinstance(part, sc.Loopout):
                part.dna_sequence = "T" * part.length
    used = sum(d.end - d.start for d in scaf.domains if isinstance(d, sc.Domain))
    print(f"scaffold used: {used} / {len(SCAF_SEQ)} ({len(SCAF_SEQ)-used} nt loop out)")

    (REPO / "designs").mkdir(exist_ok=True)
    design.write_scadnano_file(directory=str(REPO / "designs"), filename=f"{tag}.sc")
    simdir = REPO / "simulations" / tag
    simdir.mkdir(parents=True, exist_ok=True)
    design.write_oxdna_files(directory=str(simdir), filename_no_extension=tag)

    # ---- verify designed pairs and physical strand continuity
    scaf = next(s for s in design.strands if s.is_scaffold)
    scaf_d = [x for x in scaf.domains if isinstance(x, sc.Domain)]
    def scaf_prefix(sd):
        n = 0
        for x in scaf.domains:
            if x is sd:
                return n
            n += (x.end - x.start) if isinstance(x, sc.Domain) else x.length
        raise RuntimeError
    pairs = []
    for si, st in enumerate(staples):
        prior = sum(len(s2.dna_sequence) for s2 in staples[:si])
        off = 0
        for dm in st.domains:
            if not isinstance(dm, sc.Domain):
                off += dm.length
                continue
            for sd in scaf_d:
                if sd.helix != dm.helix:
                    continue
                lo, hi = max(dm.start, sd.start), min(dm.end, sd.end)
                if lo >= hi:
                    continue
                for col in range(lo, hi):
                    sp = scaf_prefix(sd)
                    sidx = sp + (col - sd.start if sd.forward else sd.end - 1 - col)
                    tp = prior + off + (col - dm.start if dm.forward else dm.end - 1 - col)
                    pairs.append((sidx, tp))
            off += dm.end - dm.start - len(dm.deletions)
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    seq_by_base = []
    for st in staples:
        seq_by_base.extend(st.dna_sequence)
    mism = sum(1 for a, b in pairs if comp[scaf.dna_sequence[a]] != seq_by_base[b])
    print(f"designed pairs: {len(pairs)}; mismatches: {mism}")
    scaf_total = sum((x.end - x.start) if isinstance(x, sc.Domain) else x.length
                     for x in scaf.domains)
    np.savetxt(simdir / "designed_pairs.txt",
               np.array([(a + 1, scaf_total + b + 1) for a, b in sorted(pairs)]), fmt="%d")

    # top-file indexing for physical checks
    top = (simdir / f"{tag}.top").read_text().splitlines()
    n = int(top[0].split()[0])
    lines = (simdir / f"{tag}.dat").read_text().splitlines()
    hdr = 3 if lines[2].startswith("E =") else 2
    pos = np.array([[float(x) for x in l.split()[0:3]] for l in lines[hdr:hdr + n]])
    # domain -> starting base index per strand (same enumeration as oxDNA)
    strand_starts = {}
    oidx = 1
    for st in [scaf] + staples:
        for dm in st.domains:
            if isinstance(dm, sc.Domain):
                strand_starts[id(dm)] = oidx
                oidx += dm.end - dm.start - len(dm.deletions)
            else:
                oidx += dm.length
    # crossover gaps: within each staple, consecutive domain terminal bases
    worst = []
    for st in staples:
        dlist = [x for x in st.domains if isinstance(x, sc.Domain)]
        for d1, d2 in zip(dlist, dlist[1:]):
            end_idx = strand_starts[id(d1)] + d1.dna_length() - 1  # last base of first domain
            start_idx = strand_starts[id(d2)]                     # first base of next
            worst.append((np.linalg.norm(pos[end_idx - 1] - pos[start_idx - 1]) * 0.85,
                          float(dlist[0].helix)))
    print(f"crossover backbone gaps (nm): max {max(w[0] for w in worst):.2f}, "
          f"mean {np.mean([w[0] for w in worst]):.2f}")
    print(f"wrote designs/{tag}.sc and simulations/{tag}/")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--size", type=float, default=8.0)
    ap.add_argument("--out-tag", default=None)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--no-vertex-staples", action="store_true")
    a = ap.parse_args()
    main(a.size, not a.no_vertex_staples, a.out_tag, a.seed)
