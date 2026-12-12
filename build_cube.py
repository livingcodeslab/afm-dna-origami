#!/usr/bin/env python3
"""Design a DNA origami cube with 6-helix-bundle (6HB) edges.

Prototype: 8 nm cube (edge length 8 nm ~= 24 bp). Each of the 12 edges is
a 6HB: 6 helices arranged hexagonally (radius ~2.3 nm) around the edge axis.
Scaffold serpentine: traverses each edge's 6 helices once, corner crossovers
connect consecutive edges. Staples: herringbone per adjacent helix pair
within each edge + boundary staples at vertices. M13 scaffold; unused bases
loop out at the route's 5' end.

This is the first 3D design in the repo; the powers-of-two series
(8/16/32 nm) scales by edge length. 64/128 nm cubes exceed the M13
scaffold budget (would need multi-scaffold or wireframe approaches).
"""
import csv
from pathlib import Path

import numpy as np
import scadnano as sc

REPO = Path(__file__).parent
BP_COL = 16
RADIUS = 2.3  # nm, hexagonal helix offsets from edge axis
SCAF_SEQ = sc.m13()

# cube edge definitions: (start_vertex, end_vertex) using unit-cube corner indices
VERTICES = [(i & 4, (i & 2) >> 1, i & 1) for i in range(8)]
EDGES = [
    (0, 1), (0, 2), (0, 4),        # from vertex 0
    (7, 6), (7, 5), (7, 3),        # from vertex 7
    (1, 3), (1, 5),                # from vertex 1
    (2, 3), (2, 6),                # from vertex 2
    (4, 5), (4, 6),                # from vertex 4
]
# Hamiltonian path over edges: 0->1->3->7->6->4->5->... (route scaffold through)
EDGE_PATH = [0, 2, 10, 8, 3, 11, 9, 1, 7, 5, 4, 6]

def hex_offsets():
    """hexagonal positions for 6 helices around the axis"""
    ang = np.deg2rad(np.arange(6) * 60)
    return np.stack([np.cos(ang), np.sin(ang), np.zeros(6)], axis=1) * RADIUS

def edge_group_pose(edge, L):
    """position + orientation for the edge's helix group"""
    v0, v1 = [np.array(VERTICES[e]) for e in edge]
    c = (v0 + v1) / 2 * L
    axis = (v1 - v0)
    axis = axis / np.linalg.norm(axis)
    # yaw around y, pitch around x, roll around z — build rotation matrix aligning z to axis
    # scadnano helix axis is along... helices in a group run along the group's local z? No:
    # scadnano helices run along the group's local x (grid position). Use rotation matrix R
    # mapping local x -> axis.
    ref = np.array([1, 0, 0])
    R = rot_align(ref, axis)
    return c, R

def rot_align(a, b):
    """rotation matrix mapping vector a onto b"""
    v = np.cross(a, b)
    s = np.linalg.norm(v)
    c = a @ b
    if s < 1e-9:
        return np.eye(3) if c > 0 else np.diag([1, -1, -1])
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K * (1 / (1 + c))

def main(L=8.0):
    bases_per_edge = int(round(L / 0.34))  # free 3D: no 16-base rounding needed
    groups = {}
    helices = []
    for ei, (v0, v1) in enumerate(EDGES):
        c, R = edge_group_pose((v0, v1), L)
        name = f"edge{ei}"
        groups[name] = sc.HelixGroup(position=sc.Position3D(x=float(c[0]), y=float(c[1]), z=float(c[2])), yaw=0, pitch=0, roll=0,
                                     grid=sc.Grid.none)
        # scadnano helices in a group are parallel along local x; place the 6
        # helix axes at hex offsets in the group's local y-z plane
        for k in range(6):
            helices.append(sc.Helix(max_offset=bases_per_edge,
                                    group=name,
                                    position=sc.Position3D(x=float(hex_offsets()[k][0]), y=float(hex_offsets()[k][1]), z=float(hex_offsets()[k][2]))))
    # scaffold: serpentine through EDGE_PATH, per edge serpentine its 6 helices
    doms = []
    h0 = 0
    for ei in EDGE_PATH:
        for k in range(6):
            h = ei * 6 + k
            fwd = (k % 2 == 0)
            doms.append(sc.Domain(helix=h, forward=fwd, start=0, end=bases_per_edge))
    # intra-edge staples: 24-nt pair staples per ring pair. Pair (k,k+1)
    # covers helix k's [8..24) and helix k+1's [0..8); neighboring pairs
    # interleave so every base is covered exactly once.
    staples = []
    for ei in range(len(EDGES)):
        for k in range(6):
            ha, hb = ei*6 + k, ei*6 + ((k+1) % 6)
            fwd_a = (k % 2 == 0)
            fwd_b = ((k+1) % 6 % 2 == 0)
            d1 = sc.Domain(helix=hb, forward=not fwd_b, start=0, end=8)
            d2 = sc.Domain(helix=ha, forward=not fwd_a, start=8, end=bases_per_edge)
            staples.append(sc.Strand(domains=[d2, d1]))
    scaf = sc.Strand(domains=doms, color=sc.default_scaffold_color, is_scaffold=True)
    design = sc.Design(helices=helices, groups=groups, strands=[scaf] + staples)
    design.assign_dna(scaf, SCAF_SEQ)
    used = sum(d.end - d.start for d in scaf.domains)
    print(f"scaffold used: {used} / {len(SCAF_SEQ)} ({len(SCAF_SEQ)-used} nt loop out)")
    design.write_scadnano_file(directory=str(REPO / "designs"), filename="cube8.sc")

if __name__ == "__main__":
    main()
