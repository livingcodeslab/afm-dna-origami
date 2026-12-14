#!/usr/bin/env python3
"""Analyze a tacoxDNA-converted TALOS cube.

Maps tacoxDNA chains back to CNDO top ids through the sequence CSV, then
reports designed-pair occupancy and rigid-aligned geometric RMSD of the
base-pair centroids against the CNDO dNode coordinates.

Usage: .venv/bin/python talos_analyze.py <base> <tacox_top> <conf>
"""
import csv
import sys
from pathlib import Path

import numpy as np

NM = 0.85


def read_cndo(base):
    lines = Path(base + "_16_CNDO.cndo").read_text().splitlines()
    top = {}
    i = 3
    while i < len(lines) and lines[i].strip():
        p = lines[i].split(",")
        top[int(p[1])] = {"up": int(p[2]), "down": int(p[3]),
                          "across": int(p[4]), "seq": p[5]}
        i += 1
    dnode = []
    triad = []
    idnt = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("dNode"):
            i += 1
            while i < len(lines) and lines[i].strip():
                dnode.append([float(x) for x in lines[i].split(",")[1:]])
                i += 1
        elif line.startswith("triad"):
            i += 1
            while i < len(lines) and lines[i].strip():
                triad.append([float(x) for x in lines[i].split(",")[1:]])
                i += 1
        elif line.startswith("id_nt"):
            i += 1
            while i < len(lines) and lines[i].strip():
                p = lines[i].split(",")
                idnt.append((int(p[0]), int(p[1]), int(p[2])))
                i += 1
        else:
            i += 1
    visited = set()
    chains = []
    for start in top:
        if start in visited:
            continue
        cur = start
        while True:
            u = top[cur]["up"]
            if u == -1 or u == cur or u in visited:
                break
            cur = u
        ch, c = [], cur
        while c != -1 and c not in visited:
            visited.add(c)
            ch.append(c)
            c = top[c]["down"]
        chains.append(ch)
    return top, np.array(dnode), idnt, chains


def read_csv(path):
    rows = []
    with open(path) as fh:
        for r in csv.reader(fh):
            if r and r[0].strip().isdigit():
                rows.append([x.strip() for x in r])
    return rows


def read_tacox_top(path):
    lines = Path(path).read_text().splitlines()
    n, ns = map(int, lines[0].split())
    bases, n3, n5, strand = [], [], [], []
    for l in lines[1:]:
        if not l.strip():
            continue
        p = l.split()
        strand.append(int(p[0])); bases.append(p[1]);
        n3.append(int(p[2])); n5.append(int(p[3]))
        assert len(bases) <= n
    chains = []
    used = set()
    for i in range(n):
        if n5[i] != -1 or i in used:
            continue
        ch = []
        c = i
        while c != -1:
            ch.append(c); used.add(c)
            c = n3[c]
        chains.append(ch)
    assert len(used) == n
    return bases, chains


def read_conf(path):
    lines = Path(path).read_text().splitlines()
    hdr = 3 if lines[2].startswith("E =") else 2
    box = float(lines[1].split("=")[1].split()[0])
    top_path = Path(sys.argv[2])
    n = int(top_path.read_text().splitlines()[0].split()[0])
    pos = np.array([[float(x) for x in l.split()[0:3]] for l in lines[hdr:hdr + n]])
    a1 = np.array([[float(x) for x in l.split()[3:6]] for l in lines[hdr:hdr + n]])
    a3 = np.array([[float(x) for x in l.split()[6:9]] for l in lines[hdr:hdr + n]])
    return pos, a1, a3, box


def main(base, top_path, conf_path):
    top, dnode, idnt, chains = read_cndo(base)
    rows = read_csv(base + "_17_sequence.csv")
    bases, tx_chains = read_tacox_top(top_path)
    chain_seq = ["".join(top[t]["seq"] for t in ch) for ch in chains]
    assert chain_seq == [r[6] for r in rows]

    # tacox chain -> CSV row by exact sequence (unique)
    seq_to_row = {r[6]: i for i, r in enumerate(rows)}
    assert len(seq_to_row) == len(rows)
    tx_chain_row = []
    tx_chain_rev = []
    for ch in tx_chains:
        s = "".join(bases[i] for i in ch)
        rev = False
        if s not in seq_to_row:
            s = s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            rev = True
        assert s in seq_to_row, "no sequence match"
        tx_chain_row.append(seq_to_row[s])
        tx_chain_rev.append(rev)

    # CNDO chain id == CSV row; map tacox base idx -> CNDO top id
    tid_for_tx = {}
    for tx_ci, ch in enumerate(tx_chains):
        row = tx_chain_row[tx_ci]
        cndo_chain = chains[row]
        if tx_chain_rev[tx_ci]:
            cndo_chain = list(reversed(cndo_chain))
        assert len(cndo_chain) == len(ch)
        for j, tx_idx in enumerate(ch):
            tid_for_tx[tx_idx] = cndo_chain[j]
    tx_for_tid = {v: k for k, v in tid_for_tx.items()}
    assert len(tx_for_tid) == len(top)

    # pairs from CNDO across
    pairs = []
    for tid, rec in top.items():
        other = rec["across"]
        if other > tid:
            pairs.append((tx_for_tid[tid], tx_for_tid[other]))
    pairs = np.array(pairs, dtype=int)
    np.savetxt(Path(top_path).with_name("talos_designed_pairs.txt"),
               pairs + 1, fmt="%d")

    pos, a1, a3, box = read_conf(conf_path)
    bs = pos + 0.4 * a1
    dpair = bs[pairs[:, 0]] - bs[pairs[:, 1]]
    dpair -= box * np.round(dpair / box)
    d = np.linalg.norm(dpair, axis=1)
    occ = ((d > 0.277) & (d < 0.784)).mean()
    print(f"designed pairs: {len(pairs)}; occupancy: {occ*100:.2f}%")

    # dNode centroid correspondence, rigid-aligned
    dnode = np.asarray(dnode)
    tri = np.asarray(dnode)
    cen = np.array([(pos[tx_for_tid[a]] + pos[tx_for_tid[b]]) / 2
                    for _, a, b in idnt])
    # unwrap PBC relative to the first centroid
    delta = cen - cen[0]
    delta -= box * np.round(delta / box)
    cen_obs = cen[0] + delta
    cen_ref = np.array([dnode[i - 1] / 8.5 for i in range(1, len(dnode) + 1)])
    P = cen_obs - cen_obs.mean(0)
    Q = cen_ref - cen_ref.mean(0)
    H = P.T @ Q
    U, S, Vt = np.linalg.svd(H)
    sign = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, sign]) @ U.T
    aligned = P @ R.T + Q.mean(0)
    per = np.linalg.norm(aligned - cen_ref, axis=1) * NM
    print(f"dNode centroid correspondence: mean {per.mean():.2f} nm, "
          f"max {per.max():.2f} nm")
    # extent of structure
    extent = (pos.max(0) - pos.min(0)) * NM
    print(f"structure extent (nm): {extent}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
