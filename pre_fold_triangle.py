#!/usr/bin/env python3
"""Geometric pre-fold of the sharp-triangle canvas into the triangular frame.

The caDNAno route lays the triangle's three sides out as flat canvas strips,
connected at the three corners by long "vertex jumps" (scaffold mega-jumps and
split corner staples with short single-stranded hinges). Relaxing those jumps
with oxDNA MD is correct but is transport-limited (whole-sheet motion against
Langevin drag), so we first assemble the frame geometrically:

  1. Cut the backbone at the 17 mega-jump bonds (> 10 nm); scaffold fragments
     define rigid segments (G1, h0, G2, side-2 serpentine, side-3 serpentine).
  2. Each mega-jump bond yields one anchor correspondence: walk inward from the
     bond ends to the nearest scaffold base (directly, or via a designed base
     pair for staple pieces). At each corner, 1 scaffold jump + 4 corner-staple
     jumps give 5 correspondences between the two adjacent segments.
  3. Assemble: side-2 fixed; Kabsch-place side-3, G1, G2 from their corner
     correspondences; place h0 between its two jump anchors.
  4. Every staple (and staple piece) inherits the rigid transform of the
     scaffold segment its designed base pairs bind to.
  5. Write a new oxDNA .conf (rotating orientation vectors too) with a box
     fitted to the folded extent.

Usage: .venv/bin/python pre_fold_triangle.py [in.dat] [out.dat]
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

SIMDIR = Path(__file__).parent / "simulations" / "triangle"
NM = 0.85
SCAF_END = 7248  # 0-based index of last scaffold base (circular strand 1)
MEGA_NM = 10.0


def load(top_path, dat_path):
    top = open(top_path).read().splitlines()
    n = int(top[0].split()[0])
    strand = np.array([int(l.split()[0]) for l in top[1:]])
    lines = open(dat_path).read().splitlines()
    # header lines: t, b, E (scadnano-export) or t, b (oxdna)
    hdr = 2
    if lines[2].startswith("E ="):
        hdr = 3
    cols = np.array([[float(x) for x in l.split()] for l in lines[hdr:hdr + n]])
    return n, strand, lines, hdr, cols


def main():
    inp = sys.argv[1] if len(sys.argv) > 1 else str(SIMDIR / "start.conf")
    outp = sys.argv[2] if len(sys.argv) > 2 else str(SIMDIR / "prefold.conf")
    top_path = SIMDIR / "sharp_triangle.top"
    pairs_path = SIMDIR / "designed_pairs.txt"

    n, strand, lines, hdr, cols = load(top_path, inp)
    assert len(cols) == n
    pos = cols[:, 0:3]
    a1 = cols[:, 3:6]
    rest = cols[:, 6:]

    pairs = np.loadtxt(pairs_path, dtype=int)
    stap2scaf = {int(t) - 1: int(s) - 1 for s, t in pairs}

    def nb_next(i):
        if i == SCAF_END:
            return 0
        if i == n - 1:
            return None
        return i + 1 if strand[i] == strand[i + 1] else None

    def nb_prev(i):
        if i == 0:
            return SCAF_END
        return i - 1 if strand[i] == strand[i - 1] else None

    # ---- mega-jump bonds
    mega = [i for i in range(n - 1)
            if strand[i] == strand[i + 1]
            and np.linalg.norm(pos[i] - pos[i + 1]) * NM > MEGA_NM]
    circ = nb_next(SCAF_END)
    if np.linalg.norm(pos[SCAF_END] - pos[circ]) * NM > MEGA_NM:
        mega.append(SCAF_END)
    print(f"mega-jump bonds: {len(mega)}")

    # ---- scaffold segments (union-find cutting scaffold mega-jumps)
    scaf_mega = {i for i in mega if strand[i] == 1}
    par = list(range(SCAF_END + 1))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for i in range(SCAF_END):
        if strand[i] == 1 and strand[i + 1] == 1 and i not in scaf_mega:
            ra, rb = find(i), find(i + 1)
            if ra != rb:
                par[ra] = rb
    seg_of = {i: find(i) for i in range(SCAF_END + 1)}
    segs = sorted(set(seg_of.values()))
    print("scaffold segments:", {s: [i for i in seg_of if seg_of[i] == s].__len__() for s in segs})

    # ---- anchor correspondences per segment pair
    def anchor_inward(i, direction):
        cur = i
        for _ in range(80):
            if cur in stap2scaf:
                return stap2scaf[cur]
            if 0 <= cur <= SCAF_END and strand[cur] == 1:
                return cur
            cur = nb_next(cur) if direction > 0 else nb_prev(cur)
            if cur is None:
                return None
        return None

    groups = {}
    for i in mega:
        j = nb_next(i)
        if j is None:
            continue
        a = anchor_inward(i, -1)
        b = anchor_inward(j, +1)
        if a is None or b is None:
            raise RuntimeError(f"no anchor for bond ({i},{j})")
        sa, sb = seg_of[a], seg_of[b]
        if sa == sb:
            continue
        groups.setdefault((sa, sb), []).append((a, b))

    # weld staples: every staple backbone bond whose designed partners span two
    # scaffold segments welds those segments (seam staples like 2DST-025/-063/
    # -118/-185/-207 at the col-1048 plane, plus any others). Each gives one
    # correspondence between the two segments.
    for i in range(SCAF_END + 1, n - 1):
        if strand[i] != strand[i + 1]:
            continue
        ai, bi = stap2scaf.get(i), stap2scaf.get(i + 1)
        if ai is None or bi is None:
            continue
        sa, sb = seg_of[ai], seg_of[bi]
        if sa == sb:
            continue
        groups.setdefault((sa, sb), []).append((ai, bi))

    for k, v in sorted(groups.items()):
        print(f"  corner {k}: {len(v)} correspondences")

    # ---- Kabsch
    def kabsch(P, Q):
        """Rigid transform mapping P onto Q (R @ p + t ~ q)."""
        Pc, Qc = P - P.mean(0), Q - Q.mean(0)
        H = Pc.T @ Qc
        U, S, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(Vt.T @ U.T))
        D = np.diag([1, 1, d])
        R = Vt.T @ D @ U.T
        t = Q.mean(0) - R @ P.mean(0)
        return R, t

    # segment -> list of base indices (scaffold)
    seg_bases = {s: np.array([i for i in seg_of if seg_of[i] == s]) for s in segs}

    # anchor sets per segment per corner
    def anchors(segA, segB):
        v = groups[(segA, segB)]
        A = np.array([pos[a] if seg_of[a] == segA else pos[b] for a, b in v])
        B = np.array([pos[b] if seg_of[b] == segB else pos[a] for a, b in v])
        return A, B

    # map: segment -> (R, t) relative to ORIGINAL canvas frame
    placements = {}

    def anchors_placed(segA, segB):
        """A = canvas anchors of segA; B = anchors of segB AFTER its own placement."""
        v = groups[(segA, segB)] if (segA, segB) in groups else groups[(segB, segA)]
        A, B = [], []
        for a, b in v:
            pa, pb = (pos[a], pos[b]) if seg_of[a] == segA else (pos[b], pos[a])
            A.append(pa)
            B.append(pb)
        A = np.array(A)
        B = np.array(B)
        if segB in placements:
            R, t = placements[segB]
            B = B @ R.T + t
        return A, B

    # staple piece -> segment via any designed partner (needed for body checks)
    piece_seg = {}
    for i in range(SCAF_END + 1, n):
        if i in stap2scaf:
            piece_seg[i] = seg_of[stap2scaf[i]]
    for i in range(SCAF_END + 1, n):
        if i not in piece_seg:
            j = nb_prev(i)
            while j is not None and j not in piece_seg and not (0 <= j <= SCAF_END):
                j = nb_prev(j)
            piece_seg[i] = seg_of[j] if (0 <= j <= SCAF_END) else piece_seg[j]
    staple_idx = np.arange(SCAF_END + 1, n)

    def body(s):
        """all bases belonging to segment s: scaffold + bound staple pieces"""
        sc = seg_bases[s]
        st = staple_idx[[piece_seg[i] == s for i in staple_idx]]
        return np.concatenate([sc, st])

    def place(moving, fixed):
        A, B = anchors_placed(moving, fixed)
        R0, t0 = kabsch(A, B)
        # Kabsch's rotation is the design's true corner relation (residual ~0.3
        # nm), but asserting anchor coincidence ignores the ~2 nm hinge offset
        # between the two duplex ends and interpenetrates the bands. Scan a
        # translation grid: keep the rotation, restore separation, using FULL
        # bodies (scaffold + staples) for clash checking.
        Pbody = pos[body(moving)]
        others = {}
        for s2_ in list(placements) + [fixed]:
            if s2_ in placements:
                others[s2_] = pos[body(s2_)] @ placements[s2_][0].T + placements[s2_][1]
            else:
                others[s2_] = pos[body(s2_)]

        from scipy.spatial import cKDTree

        def score(R, t, dec=1):
            P = (Pbody @ R.T + t)[::dec]
            anchor_res = np.linalg.norm((A @ R.T + t) - B, axis=1).max()
            contacts = 0
            tP = cKDTree(P)
            for s2_, Q in others.items():
                contacts += tP.count_neighbors(cKDTree(Q[::dec]), 0.7)
            return (contacts, anchor_res)

        # pass 1: coarse scan (decimated bodies)
        cands = []
        for dx in np.arange(-5, 5.1, 1.0):
            for dy in np.arange(-5, 5.1, 1.0):
                for dz in np.arange(-5, 5.1, 1.0):
                    t = t0 + np.array([dx, dy, dz])
                    cands.append((score(R0, t, dec=8), t))
        cands.sort(key=lambda c: c[0])
        # pass 2: full-resolution clash check on the best coarse candidates
        best = None
        for sc, t in cands[:30]:
            sc2 = score(R0, t, dec=1)
            if best is None or sc2 < best[0]:
                best = (sc2, R0, t)
        placements[moving] = (best[1], best[2])
        print(f"  placed seg {moving} next to {fixed}: anchor residual "
              f"{best[0][1]*NM:.2f} nm, full-body close contacts {best[0][0]}")

    # identify segments directly for this design (stable ids)
    H0 = [s for s in segs if len(seg_bases[s]) == 97][0]
    big = [s for s in segs if len(seg_bases[s]) == 2384]
    S2, S3 = big[0], big[1]
    rest_segs = [s for s in segs if s not in (H0, S2, S3)]
    # G2 is the 1192-segment cornered with S2; G1 the one cornered with S3
    G2 = [s for s in rest_segs if (s, S2) in groups or (S2, s) in groups][0]
    G1 = [s for s in rest_segs if s != G2][0]
    print(f"segments: S2={S2} S3={S3} G1={G1} G2={G2} h0={H0}")

    place(S3, S2)
    place(G2, S2)
    place(G1, G2)  # via the seam: well-determined by weld-staple correspondences

    # S3's twist about its (S2,S3) corner anchor line is unconstrained (the
    # anchor constellation is line-like); its other end must close the (S3,G1)
    # corner. Scan the twist to minimize that corner's anchor distances.
    A23, B23 = anchors_placed(S3, S2)
    R0s3, t0s3 = placements[S3]
    _, _, Vt23 = np.linalg.svd(B23 - B23.mean(0))
    axis23 = Vt23[0]
    K23 = np.array([[0, -axis23[2], axis23[1]],
                    [axis23[2], 0, -axis23[0]],
                    [-axis23[1], axis23[0], 0]])
    vS3G1 = groups.get((G1, S3)) or groups.get((S3, G1))
    A_s3 = np.array([pos[a] if seg_of[a] == S3 else pos[b] for a, b in vS3G1])
    B_g1 = np.array([pos[b] if seg_of[b] == G1 else pos[a] for a, b in vS3G1])
    RG1, tG1 = placements[G1]
    B_g1 = B_g1 @ RG1.T + tG1

    def s3_score(R, t):
        P = pos[body(S3)] @ R.T + t
        contacts = 0
        tP = cKDTree(P[::8])
        for s2_ in (S2, G1, G2):
            R2, t2 = placements.get(s2_, (np.eye(3), np.zeros(3)))
            Q = pos[body(s2_)] @ R2.T + t2
            contacts += tP.count_neighbors(cKDTree(Q[::8]), 0.55)
        corner = np.linalg.norm((A_s3 @ R.T + t) - B_g1, axis=1).max()
        return (contacts > 3, corner, contacts)

    best = None
    for deg in range(0, 360, 10):
        th = np.deg2rad(deg)
        Rf = (np.eye(3) + np.sin(th) * K23 + (1 - np.cos(th)) * (K23 @ K23)) @ R0s3
        tf = B23.mean(0) - Rf @ A23.mean(0)
        sc = s3_score(Rf, tf)
        if best is None or sc < best[0]:
            best = (sc, Rf, tf)
    placements[S3] = (best[1], best[2])
    print(f"  S3 twist refined: (S3,G1) corner max anchor distance "
          f"{best[0][1]*NM:.2f} nm, contacts {best[0][2]}")

    # h0: connect its two jump anchors to the placed G1/G2 anchors
    vG1 = groups.get((H0, G1)) or groups.get((G1, H0))
    vG2 = groups.get((H0, G2)) or groups.get((G2, H0))
    def anchor_pair(v, seg_self, seg_other):
        out = []
        for a, b in v:
            if seg_of[a] == seg_self:
                out.append((pos[a], pos[b]))
            else:
                out.append((pos[b], pos[a]))
        return out
    (h0_g1_self, h0_g1_other), = anchor_pair(vG1, H0, G1)
    (h0_g2_self, h0_g2_other), = anchor_pair(vG2, H0, G2)
    # target positions: the G1/G2 anchors after placement
    RG1, tG1 = placements[G1]
    RG2, tG2 = placements[G2]
    target_g1 = RG1 @ h0_g1_other + tG1
    target_g2 = RG2 @ h0_g2_other + tG2
    # place h0 TWO-ENDED (Kabsch on both anchors). The junction discrepancy
    # (target separation vs h0 contour) is spread over the two jump bonds
    # (~11 nm each); the min stage (steepest descent, no Langevin drag)
    # closes them gently before the MD relax.
    P = np.array([h0_g1_self, h0_g2_self])
    Q = np.array([target_g1, target_g2])
    R_h0, t_h0 = kabsch(P, Q)
    placements[H0] = (R_h0, t_h0)
    b1 = np.linalg.norm(R_h0 @ h0_g1_self + t_h0 - target_g1) * NM
    b2 = np.linalg.norm(R_h0 @ h0_g2_self + t_h0 - target_g2) * NM
    print(f"h0 placed two-ended: junction bonds {b1:.1f} / {b2:.1f} nm")


    # ---- apply placements: scaffold bases by segment; staple pieces by bound segment
    new_pos = pos.copy()
    new_a1 = a1.copy()

    # scaffold
    for s, bases in seg_bases.items():
        R, t = placements.get(s, (np.eye(3), np.zeros(3)))
        new_pos[bases] = pos[bases] @ R.T + t
        new_a1[bases] = a1[bases] @ R.T

    # staple piece -> segment via any designed partner
    piece_seg = {}
    for i in range(SCAF_END + 1, n):
        if i in stap2scaf:
            piece_seg[i] = seg_of[stap2scaf[i]]
    for i in range(SCAF_END + 1, n):
        if i not in piece_seg:
            # hinge T or unpaired: inherit from previous backbone neighbor
            j = nb_prev(i)
            while j is not None and j not in piece_seg and not (0 <= j <= SCAF_END):
                j = nb_prev(j)
            piece_seg[i] = seg_of[j] if (0 <= j <= SCAF_END) else piece_seg.get(j, S2)
    staple_idx = np.arange(SCAF_END + 1, n)
    for s in segs:
        R, t = placements.get(s, (np.eye(3), np.zeros(3)))
        m = np.array([piece_seg[i] == s for i in staple_idx])
        idx = staple_idx[m]
        new_pos[idx] = pos[idx] @ R.T + t
        new_a1[idx] = a1[idx] @ R.T

    # ---- validation
    # per-corner anchor debug: placed distance for every correspondence
    print("corner anchor residuals after full assembly (nm):")
    for (sa, sb), v in groups.items():
        for a, b in v:
            Ra, ta = placements.get(sa, (np.eye(3), np.zeros(3)))
            Rb, tb = placements.get(sb, (np.eye(3), np.zeros(3)))
            da = np.linalg.norm(pos[a] @ Ra.T + ta - (pos[b] @ Rb.T + tb)) * NM
            print(f"  segs {sa}/{sb}: bases {a},{b}: {da:.2f}")
    # minimum backbone bond length (FENE divergence guard)
    blen = []
    for i in range(n - 1):
        if strand[i] == strand[i + 1]:
            blen.append(np.linalg.norm(new_pos[i] - new_pos[i + 1]))
    blen.append(np.linalg.norm(new_pos[SCAF_END] - new_pos[0]))
    print(f"backbone bonds: min {min(blen)*NM:.2f} nm, max {max(blen)*NM:.2f} nm")
    assert min(blen) * NM > 0.40, "suspiciously short bond present"
    worst = 0.0
    for i in mega:
        j = nb_next(i)
        d = np.linalg.norm(new_pos[i] - new_pos[j]) * NM
        worst = max(worst, d)
    print(f"worst mega-jump bond after pre-fold: {worst:.2f} nm")
    # designed base pairs: distance between backbone positions
    p = pairs[:, 0] - 1
    q = pairs[:, 1] - 1
    bp_d = np.linalg.norm(new_pos[p] - new_pos[q], axis=1) * NM
    print(f"designed-pair backbone dist: mean {bp_d.mean():.2f} nm, max {bp_d.max():.2f} nm")
    # inter-segment clash check (coarse grid)
    print(f"folded extent: {(new_pos.max(0)-new_pos.min(0))*NM} nm")

    # recenter inside the box (avoid PBC wrap of an offset structure)
    ext = (new_pos.max(0) - new_pos.min(0)) * NM / NM  # in oxDNA units
    box = float(np.ceil(ext.max() + 40))
    new_pos += box / 2.0 - 0.5 * (new_pos.max(0) + new_pos.min(0))
    new_cols = np.hstack([new_pos, new_a1, rest])
    with open(outp, "w") as fh:
        fh.write("t = 0\n")
        fh.write(f"b = {box} {box} {box}\n")
        if lines[2].startswith("E ="):
            fh.write(lines[2] + "\n")
        for row in new_cols:
            fh.write(" ".join(f"{x:.10g}" for x in row) + "\n")
    print(f"wrote {outp} (box {box})")


if __name__ == "__main__":
    main()
