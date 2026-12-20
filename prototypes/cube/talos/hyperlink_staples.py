#!/usr/bin/env python3
"""Re-route the octa42m staples for far more strand-to-strand crossovers.

octa42m holds its 72 duplexes (12 edges x 6 helices) together with a
3,846-nt scaffold and 89 staples (4,104 nt) whose routing contains only 242
staple-staple crossovers (consecutive nts of one staple on two different
helices).  This script rewrites the staple routing to use many more:

  * the 408 unpaired staple nucleotides (TALOS spacer nts between crossover
    junctions) are dropped, leaving 3,846 scaffold + 3,696 paired staple nts;
  * every paired staple nt is covered by exactly one linear staple strand
    built from intra-helix axial steps (in the staple 5'->3' direction) and
    crossover steps picked from the geometric candidate set: design dNode
    distance 1.8-2.7 nm and backbone-site distance < 1.0 oxDNA unit
    (0.85 nm) at min.dat -- 914 links, of which the original design already
    uses 242;
  * the crossover selection is a MILP (scipy.optimize.milp / HiGHS) that
    maximises the crossover count subject to: at most one 3' and one 5'
    neighbour per nt, axial runs >= MIN_SEGMENT nt between cuts on a helix,
    strand lengths in [MIN_STRAND_NT, MAX_STRAND_NT], and no cycles or
    out-of-range strands (lazy constraints, repaired and re-solved).

The scaffold is untouched: same 3,846 particles, same connectivity, same
sequence, same base pairing.  All particle identities/bases are preserved;
only the staple backbone connectivity and the particle numbering change.

Usage:
  hyperlink_staples.py --design prototypes/cube/talos/networks/octa42m \
      --out prototypes/cube/talos/networks/octa42m_x
"""
import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bundle_cohesion as BC
import talos_analyze as TA

NM = 0.85                   # oxDNA length unit -> nm
AXIAL_MAX_NM = 0.5          # design dNode step of one base pair (0.34 nm)
CROSSOVER_MIN_NM = 1.8      # design dNode separation window for a crossover
CROSSOVER_MAX_NM = 2.7
CROSSOVER_MAX_UNITS = 1.0   # max backbone-site distance at min.dat (0.85 nm)
MIN_SEGMENT = 3             # axial nts between two cuts on one helix
MIN_STRAND_NT = 20
MAX_STRAND_NT = 150
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def read_conf_rows(path, n):
    """Raw particle lines, positions, a1, box of an oxDNA conf."""
    lines = Path(path).read_text().splitlines()
    hdr = 3 if lines[2].startswith("E =") else 2
    box = float(lines[1].split("=")[1].split()[0])
    rows = lines[hdr:hdr + n]
    assert len(rows) == n, f"{path}: expected {n} particles, got {len(rows)}"
    vals = np.array([[float(x) for x in r.split()[:9]] for r in rows])
    return rows, vals[:, :3], vals[:, 3:6], box


def load_design(design_dir):
    """Load the TALOS design, its min.top connectivity and min.dat geometry."""
    design_dir = Path(design_dir)
    base = str(sorted((design_dir / "sources").glob("*_16_CNDO.cndo"))[0]
               ).removesuffix("_16_CNDO.cndo")
    (topo, dnode, idnt, chains, tx_for_tid, pairs,
     id_pairs) = BC.map_design(base, design_dir / "min.top")
    strand, bases, n3, n5 = BC.read_top(design_dir / "min.top")
    npart = len(bases)
    scaf_strand = int(np.argmax(np.bincount(strand)))
    n_dn = len(idnt)
    dnode_nm = np.asarray(dnode) / 10.0
    # dNode -> (scaffold nt, paired staple nt), min.top particle indices
    scaf_nt = np.empty(n_dn, int)
    staple_nt = np.empty(n_dn, int)
    for k in range(n_dn):
        a, b = id_pairs[k]
        assert (strand[a] == scaf_strand) != (strand[b] == scaf_strand), k
        scaf_nt[k] = a if strand[a] == scaf_strand else b
        staple_nt[k] = b if strand[a] == scaf_strand else a
    rows, pos, a1, box = read_conf_rows(design_dir / "min.dat", npart)
    return {
        "base": base, "design_dir": design_dir, "topo": topo,
        "dnode_nm": dnode_nm, "idnt": idnt, "chains": chains,
        "pairs": pairs, "id_pairs": id_pairs, "strand": strand,
        "bases": bases, "n3": n3, "n5": n5, "npart": npart,
        "scaf_strand": scaf_strand, "scaf_nt": scaf_nt,
        "staple_nt": staple_nt, "rows": rows, "pos": pos, "a1": a1,
        "box": box,
    }


def helix_lattice(dnode_nm, scaf_nt, n3, strand, scaf_strand):
    """Group the dNodes into stacked helices, ordered 5'->3' along staples.

    Two dNodes are axial neighbours when they are one base-pair step apart in
    the design (0.34 nm).  Helices are the resulting chains; each chain is
    oriented along the staple 5'->3' direction, taken from the axial steps of
    the original scaffold (staples run antiparallel to it).
    """
    n = len(dnode_nm)
    tree = cKDTree(dnode_nm)
    adj = defaultdict(list)
    for i, j in tree.query_pairs(AXIAL_MAX_NM):
        adj[i].append(j)
        adj[j].append(i)
    ends = sorted(k for k in range(n) if len(adj[k]) == 1)
    chains, seen = [], set()
    for e in ends:
        if e in seen:
            continue
        ch, cur = [e], e
        seen.add(e)
        while True:
            nxt = [j for j in adj[cur] if j not in seen]
            if not nxt:
                break
            cur = nxt[0]
            seen.add(cur)
            ch.append(cur)
        chains.append(ch)
    assert len(seen) == n, "dNode set is not a union of chains"
    raw_pos = np.full(n, -1)
    for ch in chains:
        for p, k in enumerate(ch):
            raw_pos[k] = p
    node_of_scaf = {int(scaf_nt[k]): k for k in range(n)}
    votes = defaultdict(Counter)
    for i in range(len(n3)):
        j = n3[i]
        if j < 0 or strand[i] != scaf_strand or strand[j] != scaf_strand:
            continue
        a, b = node_of_scaf.get(i), node_of_scaf.get(j)
        if a is None or b is None:
            continue
        if (raw_pos[a] - raw_pos[b]) in (1, -1) and \
                any(a in ch and b in ch for ch in chains):
            votes[chains.index(next(ch for ch in chains if a in ch))
                  ][int(raw_pos[b] - raw_pos[a])] += 1
    hp = {}
    for h, ch in enumerate(chains):
        v = {d: c for d, c in votes.get(h, {}).items() if d in (1, -1)}
        assert len(v) == 1, f"helix {h}: ambiguous scaffold direction {v}"
        scaffold_step = list(v)[0]
        seq = ch if scaffold_step == -1 else list(reversed(ch))
        hp[h] = seq
    helix_of = np.full(n, -1)
    pos_of = np.full(n, -1)
    for h, seq in hp.items():
        for p, k in enumerate(seq):
            helix_of[k] = h
            pos_of[k] = p
    assert (helix_of >= 0).all()
    return hp, helix_of, pos_of


def crossover_candidates(dnode_nm, bbs, staple_nt):
    """Inter-helix dNode pairs that are close enough to be joined by a bond."""
    tree = cKDTree(dnode_nm)
    geo = [(i, j) for i, j in tree.query_pairs(CROSSOVER_MAX_NM)
           if np.linalg.norm(dnode_nm[i] - dnode_nm[j]) >= CROSSOVER_MIN_NM]
    tb = cKDTree(bbs[staple_nt])
    close = set(tb.query_pairs(CROSSOVER_MAX_UNITS))
    cand = sorted((i, j) for i, j in geo if (i, j) in close)
    bbd = {e: float(np.linalg.norm(bbs[staple_nt[e[0]]] -
                                   bbs[staple_nt[e[1]]])) for e in cand}
    return cand, bbd


class Routing:
    """MILP over directed crossover links, optional nicks and ends."""

    def __init__(self, hp, cand, bbd):
        self.hp = hp
        self.cand = cand
        self.n = sum(len(v) for v in hp.values())
        m = len(cand)
        self.m = m
        self.n3_off = 2 * m
        self.n5_off = 2 * m + self.n
        self.nvar = 2 * m + 2 * self.n
        out_vars = defaultdict(list)
        in_vars = defaultdict(list)
        for e, (u, v) in enumerate(cand):
            out_vars[u].append(2 * e)
            in_vars[v].append(2 * e)
            out_vars[v].append(2 * e + 1)
            in_vars[u].append(2 * e + 1)
        self.out_vars = out_vars
        self.in_vars = in_vars
        self.dir_of = {}
        for e, (u, v) in enumerate(cand):
            self.dir_of[(u, v)] = 2 * e
            self.dir_of[(v, u)] = 2 * e + 1
        self.base_rows = self._base_rows()
        self.cost = np.zeros(self.nvar)
        for e in range(m):
            pen = 1e-4 * bbd[cand[e]] / CROSSOVER_MAX_UNITS
            self.cost[2 * e] = -(1.0 - pen)
            self.cost[2 * e + 1] = -(1.0 - pen)

    def cut3(self, h, p):
        """Terms that are 1 when the axial bond hp[h][p] -> hp[h][p+1] is cut."""
        u = self.hp[h][p]
        d = {k: 1.0 for k in self.out_vars.get(u, [])}
        d[self.n3_off + u] = 1.0
        return d

    def cut5(self, h, p):
        w = self.hp[h][p + 1]
        d = {k: 1.0 for k in self.in_vars.get(w, [])}
        d[self.n5_off + w] = 1.0
        return d

    def _base_rows(self):
        rows = []

        def add(coefs, lo, hi):
            rows.append((coefs, lo, hi))

        inf = np.inf
        for u, lst in self.out_vars.items():
            d = {k: 1.0 for k in lst}
            d[self.n3_off + u] = 1.0
            add(d, -inf, 1.0)
        for u, lst in self.in_vars.items():
            d = {k: 1.0 for k in lst}
            d[self.n5_off + u] = 1.0
            add(d, -inf, 1.0)
        for h, seq in self.hp.items():
            L = len(seq)
            # a cut is seen from both sides: 3' side leaves, 5' side arrives
            for p in range(L - 1):
                a, b = self.cut3(h, p), self.cut5(h, p)
                d = dict(a)
                for k, v in b.items():
                    d[k] = d.get(k, 0.0) - v
                add(d, 0.0, 0.0)
            # helix 5' end has no predecessor, 3' end has no successor
            u0, uL = seq[0], seq[-1]
            d = {k: 1.0 for k in self.in_vars.get(u0, [])}
            d[self.n5_off + u0] = 1.0
            add(d, 1.0, 1.0)
            d = {k: 1.0 for k in self.out_vars.get(uL, [])}
            d[self.n3_off + uL] = 1.0
            add(d, 1.0, 1.0)
            # axial runs at the helix ends must also be >= MIN_SEGMENT
            for p in range(L - 1):
                if p < MIN_SEGMENT - 1 or p > L - 1 - MIN_SEGMENT:
                    add(self.cut3(h, p), -inf, 0.0)
            for p in range(L - 1):
                for q in range(p + 1, min(p + MIN_SEGMENT, L - 1)):
                    d = dict(self.cut3(h, p))
                    for k, v in self.cut3(h, q).items():
                        d[k] = d.get(k, 0.0) + v
                    add(d, -inf, 1.0)
        return rows

    def solve(self, extra_rows, time_limit=900.0, min_len=MIN_STRAND_NT,
              max_len=MAX_STRAND_NT):
        """Maximise crossovers with exact strand-length bookkeeping.

        d[k] is the position of nt k inside its own strand (1 = 5' end).
        Strands are then exactly the length of their last nt's d, and the
        strictly increasing d around every strand forbids closed cycles.
        """
        m = max_len
        doff = self.nvar
        nvar = self.nvar + self.n
        rows = list(self.base_rows) + list(extra_rows)
        for h, seq in self.hp.items():
            for p in range(len(seq) - 1):
                u, w = seq[p], seq[p + 1]
                cut = {self.n3_off + u: m}
                for k in self.out_vars.get(u, []):
                    cut[k] = m
                lo_row = {doff + w: 1.0, doff + u: -1.0}
                hi_row = {doff + w: 1.0, doff + u: -1.0}
                for k, v in cut.items():
                    lo_row[k] = v
                    hi_row[k] = -v
                # ret = 1 - cut: d[w] = d[u] + 1 when the axial bond is kept
                rows.append((lo_row, 1.0, np.inf))
                rows.append((hi_row, -np.inf, 1.0))
        for j, (u, v) in enumerate(self.cand):
            for var, a, b in ((2 * j, u, v), (2 * j + 1, v, u)):
                rows.append(({doff + b: 1.0, doff + a: -1.0, var: -m},
                             1.0 - m, np.inf))
                rows.append(({doff + b: 1.0, doff + a: -1.0, var: m},
                             -np.inf, 1.0 + m))
        for k in range(self.n):
            rows.append(({doff + k: 1.0, self.n5_off + k: m}, -np.inf,
                         1.0 + m))
            rows.append(({doff + k: 1.0, self.n3_off + k: -float(min_len)},
                         0.0, np.inf))
        cost = np.zeros(nvar)
        cost[:self.nvar] = self.cost
        lbnd = np.zeros(nvar)
        ubnd = np.ones(nvar)
        lbnd[doff:] = 1.0
        ubnd[doff:] = float(max_len)
        ri, cj, vv, lo, hi = [], [], [], [], []
        for r, (coefs, l, h) in enumerate(rows):
            lo.append(l)
            hi.append(h)
            for k, v in coefs.items():
                ri.append(r)
                cj.append(k)
                vv.append(v)
        A = sp.csr_matrix((vv, (ri, cj)), shape=(len(rows), nvar))
        res = milp(c=cost, integrality=np.ones(nvar),
                   bounds=Bounds(lbnd, ubnd),
                   constraints=LinearConstraint(A, np.array(lo), np.array(hi)),
                   options={"time_limit": time_limit, "presolve": True,
                            "mip_rel_gap": 0.01})
        assert res.x is not None, f"MILP failed: {res.message}"
        x = np.round(res.x).astype(int)
        selected = []
        for e, (u, v) in enumerate(self.cand):
            if x[2 * e]:
                selected.append((u, v))
            elif x[2 * e + 1]:
                selected.append((v, u))
        nicks = {k: (bool(x[self.n3_off + k]), bool(x[self.n5_off + k]))
                 for k in range(self.n)}
        return selected, nicks, res.status


def build_strands(hp, helix_of, pos_of, n, selected, nicks):
    """Turn a crossover set + termini into linear strands (dNode lists)."""
    succ_c = {u: v for u, v in selected}
    pred_c = {v: u for u, v in selected}
    cut = set()
    for u, v in selected:
        cut.add((int(helix_of[u]), int(pos_of[u])))
        cut.add((int(helix_of[v]), int(pos_of[v]) - 1))
    for k, (a, b) in nicks.items():
        h, p = int(helix_of[k]), int(pos_of[k])
        if a:                                  # k ends a strand
            cut.add((h, p))
        if b:                                  # k starts a strand
            cut.add((h, p - 1))
    succ = [None] * n
    pred = [None] * n
    for k in range(n):
        h, p = int(helix_of[k]), int(pos_of[k])
        if k in succ_c:
            succ[k] = succ_c[k]
        elif (h, p) not in cut and p + 1 < len(hp[h]):
            succ[k] = hp[h][p + 1]
        if k in pred_c:
            pred[k] = pred_c[k]
        elif (h, p - 1) not in cut and p > 0:
            pred[k] = hp[h][p - 1]
    strands, seen, cycles = [], set(), []
    for k in range(n):
        if pred[k] is not None or k in seen:
            continue
        ch, cur = [], k
        while cur is not None and cur not in seen:
            seen.add(cur)
            ch.append(cur)
            cur = succ[cur]
        strands.append(ch)
    for k in range(n):
        if k in seen:
            continue
        cyc, cur = [], k
        while cur is not None and cur not in seen:
            seen.add(cur)
            cyc.append(cur)
            cur = succ[cur]
        cycles.append(cyc)
    return strands, cycles, succ, pred, cut


def repair_nicks(hp, helix_of, pos_of, strands, succ, pred, cut,
                 min_len, max_len):
    """Split strands longer than max_len at a legal plain nick."""
    for _ in range(400):
        over = [s for s in strands if len(s) > max_len]
        if not over:
            return strands, all(len(s) >= min_len for s in strands)
        moved = False
        for s in over:
            best = None
            for i in range(len(s) - 1):
                a, b = s[i], s[i + 1]
                if helix_of[a] != helix_of[b]:
                    continue                       # crossover, not an axial bond
                if len(s[:i + 1]) < min_len or len(s[i + 1:]) < min_len:
                    continue
                h, p = int(helix_of[a]), int(pos_of[a])
                if any(hh == h and abs(q - p) < MIN_SEGMENT
                       for (hh, q) in cut):
                    continue
                score = abs(len(s) / 2 - len(s[:i + 1]))
                if best is None or score < best[0]:
                    best = (score, i, h, p)
            if best is not None:
                _, split, h, p = best
                cut.add((h, p))
                strands.remove(s)
                strands.append(s[:split + 1])
                strands.append(s[split + 1:])
                moved = True
                break
        if not moved:
            return strands, False
    return strands, False


def strands_to_pairs(strands):
    succ, pred = {}, {}
    for ch in strands:
        for a, b in zip(ch, ch[1:]):
            succ[a] = b
            pred[b] = a
    return succ, pred


def route(design, min_seg=MIN_SEGMENT, min_len=MIN_STRAND_NT,
          max_len=MAX_STRAND_NT, time_limit=600.0, verbose=True):
    """Solve the crossover routing MILP and split over-long strands."""
    hp, helix_of, pos_of = design["hp"], design["helix_of"], design["pos_of"]
    cand, bbd = design["cand"], design["bbd"]
    n = design["n_dn"]
    rt = Routing(hp, cand, bbd)
    selected, nicks, status = rt.solve([], time_limit=time_limit,
                                       min_len=min_len, max_len=max_len)
    strands, cycles, succ, pred, cut = build_strands(
        hp, helix_of, pos_of, n, selected, nicks)
    assert not cycles, f"{len(cycles)} strands close on themselves"
    strands, ok = repair_nicks(hp, helix_of, pos_of, strands, succ, pred,
                               cut, min_len, max_len)
    assert ok, "strand length repair failed"
    succ, pred = strands_to_pairs(strands)
    if verbose:
        lens = [len(s) for s in strands]
        print(f"  MILP status {status}: {len(selected)} crossovers, "
              f"{len(strands)} strands, "
              f"lengths {min(lens)}-{max(lens)} nt")
    return selected, strands, succ, pred, cut


def emit(design, out_dir, strands, selected, cut):
    """Write the filtered/renumbered design: c.top, c.dat, pairs, JSON."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    n = design["n_dn"]
    strand, bases = design["strand"], design["bases"]
    scaf_strand = design["scaf_strand"]
    # scaffold order 5'->3' (walk from the nt with no 5' neighbour)
    scaf_order = []
    for i in range(design["npart"]):
        if strand[i] == scaf_strand and design["n5"][i] == -1:
            c = i
            while c != -1:
                scaf_order.append(c)
                c = design["n3"][c]
            break
    assert len(scaf_order) == int((strand == scaf_strand).sum())
    # new particle numbering: strand blocks, index increasing 3'->5' within a
    # block (same convention as tacoxDNA's c.top)
    blocks = [("scaffold", scaf_order)]
    for ch in strands:
        blocks.append(("staple", [int(design["staple_nt"][k]) for k in ch]))
    order = []
    block_index = []
    for si, (kind, nts) in enumerate(blocks):
        rev = nts[::-1]
        block_index.append(list(range(len(order), len(order) + len(rev))))
        for i in rev:
            order.append(i)
    new_of_old = {old: new for new, old in enumerate(order)}
    assert len(new_of_old) == len(order) == 7542, len(order)
    # top
    n3_new = np.full(len(order), -1, int)
    n5_new = np.full(len(order), -1, int)
    lines = [f"{len(order)} {len(blocks)}"]
    sids = np.empty(len(order), int)
    for si, idxs in enumerate(block_index):
        for j, p in enumerate(idxs):
            n3_new[p] = idxs[j - 1] if j > 0 else -1
            n5_new[p] = idxs[j + 1] if j + 1 < len(idxs) else -1
            sids[p] = si + 1
    for p, old in enumerate(order):
        lines.append(f"{sids[p]} {bases[old]} {n3_new[p]} {n5_new[p]}")
    (out_dir / "c.top").write_text("\n".join(lines) + "\n")
    # conf: retained particles of min.dat in the new order
    hdr = ["t = 0", f"b = {design['box']:.6f} {design['box']:.6f} "
                    f"{design['box']:.6f}", "E = 0 0 0"]
    body = [design["rows"][old] for old in order]
    (out_dir / "c.dat").write_text("\n".join(hdr + body) + "\n")
    # designed pairs, 1-indexed, in the new numbering
    pair_list = np.array([[new_of_old[int(design["scaf_nt"][k])],
                           new_of_old[int(design["staple_nt"][k])]]
                          for k in range(n)], dtype=int)
    np.savetxt(out_dir / "talos_designed_pairs.txt", pair_list + 1, fmt="%d")
    return {"order": order, "new_of_old": new_of_old, "pair_list": pair_list,
            "sids": sids, "n3": n3_new, "n5": n5_new, "blocks": blocks,
            "block_index": block_index}


def write_routing(design, out_dir, em, selected, strands, stats):
    """Write hyperlink_routing.json and the new strand sequences."""
    out_dir = Path(out_dir)
    order = em["order"]
    blocks = em["blocks"]
    block_index = em["block_index"]
    seqs = ["".join(design["bases"][order[p]] for p in idxs[::-1])
            for idxs in block_index]
    strand_rows = []
    with open(out_dir / "staples_hyperlinked.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["strand", "type", "length_nt", "sequence_5to3"])
        for i, ((kind, _), idxs) in enumerate(zip(blocks, block_index)):
            w.writerow([i + 1, kind, len(seqs[i]), seqs[i]])
            strand_rows.append({"strand": i + 1, "type": kind,
                                "length_nt": len(seqs[i])})
    with open(out_dir / "staples_hyperlinked.fasta", "w") as fh:
        for i, ((kind, _), idxs) in enumerate(zip(blocks, block_index)):
            fh.write(f">strand{i + 1} {kind} {len(seqs[i])}nt\n{seqs[i]}\n")
    crossing = []
    segs = []
    for ch in strands:
        run = 1
        for a, b in zip(ch, ch[1:]):
            if design["helix_of"][a] == design["helix_of"][b]:
                run += 1
            else:
                segs.append(run)
                run = 1
                crossing.append({
                    "from_dnode": int(a), "to_dnode": int(b),
                    "from_helix": int(design["helix_of"][a]),
                    "to_helix": int(design["helix_of"][b]),
                    "axial_offset": int(abs(int(design["pos_of"][a]) -
                                            int(design["pos_of"][b]))),
                    "design_dnode_nm": round(float(np.linalg.norm(
                        design["dnode_nm"][a] - design["dnode_nm"][b])), 3),
                    "bb_min_dat_units": round(float(design["bbd"][
                        (min(a, b), max(a, b))]), 3)})
        segs.append(run)
    routing = {
        "name": out_dir.name,
        "parent": design["design_dir"].name,
        "particles": len(order),
        "scaffold_nt": 3846,
        "staple_nt": int(sum(len(s) for s in strands)),
        "dropped_unpaired_staple_nt": 408,
        "n_staple_strands": len(strands),
        "strand_lengths": {"min": min(len(s) for s in strands),
                           "max": max(len(s) for s in strands),
                           "mean": round(float(np.mean([len(s) for s in
                                                       strands])), 2)},
        "staple_length_hist": {str(k): v for k, v in sorted(
            Counter(len(s) for s in strands).items())},
        "segment_nt": {"min": min(segs), "max": max(segs),
                       "mean": round(float(np.mean(segs)), 2)},
        "crossover_candidates": len(design["cand"]),
        "crossovers": len(crossing),
        "candidate_links_used": len(crossing),
        "id_pairs": em["pair_list"].tolist(),
        "helix_of": [int(x) for x in design["helix_of"]],
        "pos_of": [int(x) for x in design["pos_of"]],
        "crossings": crossing,
        "strands": strand_rows,
        "stats": stats,
    }
    (out_dir / "hyperlink_routing.json").write_text(
        json.dumps(routing, indent=1) + "\n")
    return routing


def validate(design, em, strands):
    """Check linearity, coverage, base pairing and starting bond lengths."""
    order = em["order"]
    new_of_old = em["new_of_old"]
    pair_list = em["pair_list"]
    sids = em["sids"]
    n3_new = em["n3"]
    n5_new = em["n5"]
    blocks = em["blocks"]
    out = {}
    npart = len(order)
    out["particles"] = npart
    out["strands"] = int(sids.max())
    # 1. linear strands, full coverage, no cycles
    walked = set()
    n_ends3 = int((n3_new == -1).sum())
    n_ends5 = int((n5_new == -1).sum())
    assert n_ends3 == n_ends5 == len(blocks), (n_ends3, n_ends5, len(blocks))
    for p in range(npart):
        if n5_new[p] != -1 or p in walked:
            continue
        c = p
        while c != -1:
            assert c not in walked, f"particle {c} in two strands"
            walked.add(c)
            c = n3_new[c]
    assert len(walked) == npart, f"covered {len(walked)}/{npart}"
    out["linear"] = True
    out["coverage"] = f"{len(walked)}/{npart}"
    # 2. scaffold untouched: 3846 nts, one strand, same partners
    assert sum(1 for i in order
               if design["strand"][i] == design["scaf_strand"]) == 3846
    assert sum(1 for kind, _ in blocks if kind == "scaffold") == 1
    for p in range(npart):
        old = order[p]
        if design["strand"][old] != design["scaf_strand"]:
            continue
        for old_nb, new_nb in ((design["n3"][old], n3_new[p]),
                               (design["n5"][old], n5_new[p])):
            if old_nb == -1:
                assert new_nb == -1
            else:
                assert design["strand"][old_nb] == design["scaf_strand"]
                assert new_nb == new_of_old[old_nb]
    out["scaffold_connectivity"] = "unchanged (3846 nt, 1 strand)"
    # 3. designed base pairs still Watson-Crick and same partners
    bad = 0
    for a, b in pair_list:
        if COMP.get(design["bases"][order[a]]) != design["bases"][order[b]]:
            bad += 1
    assert bad == 0, f"{bad} non-complementary designed pairs"
    out["designed_pairs"] = int(len(pair_list))
    out["non_complementary_pairs"] = bad
    # 4. backbone-site bond lengths in the starting conf (min.dat geometry)
    pos = np.array([design["pos"][old] for old in order])
    a1 = np.array([design["a1"][old] for old in order])
    bb = pos - 0.4 * a1
    bonds = np.where(n3_new >= 0)[0]
    d = np.linalg.norm(bb[bonds] - bb[n3_new[bonds]], axis=1)
    new_bonds = []
    for ch in strands:
        for a, b in zip(ch, ch[1:]):
            if design["helix_of"][a] != design["helix_of"][b]:
                new_bonds.append(new_of_old[int(design["staple_nt"][a])])
    new_bonds = np.array(new_bonds)
    dn = np.linalg.norm(bb[new_bonds] - bb[n3_new[new_bonds]], axis=1)
    out["new_crossover_bonds"] = int(len(new_bonds))
    out["crossover_bond_nm_max"] = round(float(dn.max() * NM), 3)
    out["crossover_bond_nm_mean"] = round(float(dn.mean() * NM), 3)
    out["crossover_bond_units_max"] = round(float(dn.max()), 3)
    assert dn.max() < 0.9 / NM, f"new crossover bond {dn.max()*NM:.2f} nm too long"
    out["all_bonds_nm_max"] = round(float(d.max() * NM), 3)
    out["all_bonds_gt_085nm"] = int((d * NM > 0.85).sum())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", default=str(HERE / "networks/octa42m"))
    ap.add_argument("--out", default=str(HERE / "networks/octa42m_x"))
    ap.add_argument("--min-len", type=int, default=MIN_STRAND_NT)
    ap.add_argument("--max-len", type=int, default=MAX_STRAND_NT)
    ap.add_argument("--time-limit", type=float, default=600.0)
    args = ap.parse_args()
    design = load_design(args.design)
    dnode_nm = design["dnode_nm"]
    hp, helix_of, pos_of = helix_lattice(
        dnode_nm, design["scaf_nt"], design["n3"], design["strand"],
        design["scaf_strand"])
    design["hp"], design["helix_of"], design["pos_of"] = hp, helix_of, pos_of
    design["n_dn"] = len(dnode_nm)
    bbs = design["pos"] - 0.4 * design["a1"]
    cand, bbd = crossover_candidates(dnode_nm, bbs, design["staple_nt"])
    design["cand"], design["bbd"] = cand, bbd
    print(f"helices: {len(hp)} (lens {sorted(set(len(v) for v in hp.values()))})")
    print(f"crossover candidates: {len(cand)} "
          f"(bb < 0.85 unit: {sum(1 for e in cand if bbd[e] < 0.85)})")
    selected, strands, succ, pred, cut = route(
        design, min_len=args.min_len, max_len=args.max_len,
        time_limit=args.time_limit)
    print(f"crossovers: {len(selected)}")
    em = emit(design, args.out, strands, selected, cut)
    stats = validate(design, em, strands)
    routing = write_routing(design, args.out, em, selected, strands, stats)
    stats["crossover_candidates"] = len(design["cand"])
    stats["candidate_links_used"] = len(routing["crossings"])
    stats["staple_strands"] = len(strands)
    stats["staple_length_nt"] = routing["strand_lengths"]
    stats["segment_nt"] = routing["segment_nt"]
    (Path(args.out) / "hyperlink_stats.json").write_text(
        json.dumps(stats, indent=2) + "\n")
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    main()
