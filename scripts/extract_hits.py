#!/usr/bin/env python3
"""
Turn the finished Mason runs into one small file, data/mason_hits.json, that kmc_mason.py reads.

Compares the atoms before and after each hit and lists the missing atoms and extra atoms on the crystal grid, measured
from the middle of the hit. Missing and extra atoms on the outermost layer of a strand are left out.
Covers solid, 20 nm strands (10_compare) and 10 nm strands (12_mason_rerun). The nanocrystalline hits need every grain
handled on its own grid, which this script doesn't do yet, so it keeps the ones already in the file.

Usage: python scripts/extract_hits.py                (needs numpy and scipy, and the big LAMMPS files)
"""
import csv                                           # reads the start depths
import itertools                                     # makes all the combinations
import json                                          # saves the hits
from pathlib import Path                             # file paths

import numpy as np                                   # number and array tools
from scipy.sparse import coo_matrix                  # used to find touching gaps
from scipy.sparse.csgraph import connected_components  # groups touching gaps
from scipy.spatial import cKDTree                    # quickly finds the closest atom

from kmc_mason import strands                        # the ideal strand shape the KMC uses

ROOT = Path(__file__).resolve().parent.parent        # the repo folder
SPACING = {300: 3.1688, 900: 3.1804}                 # size of the tungsten crystal cell with this force model, in angstroms
NN = np.array(list(itertools.product((-1, 1), repeat=3)))  # the 8 closest neighbors on the grid


def read(path):
    """Positions sorted by atom number, box size, and which sides repeat."""
    raw = path.read_bytes()
    start = raw.rindex(b"ITEM: TIMESTEP")            # the last picture in the file
    body = raw.index(b"\n", raw.index(b"ITEM: ATOMS", start)) + 1  # where the atoms begin
    head = raw[start:body].split(b"\n")
    box = np.array([[float(x) for x in line.split()[:2]] for line in head[5:8]])  # low and high edge of each side
    rows = np.array(raw[body:].split(), float).reshape(-1, 5)  # number, type, x, y, z
    rows = rows[np.argsort(rows[:, 0])]              # put atoms in order
    return rows[:, 2:5] - box[:, 0], box[:, 1] - box[:, 0], np.array([w == b"pp" for w in head[4].split()[3:6]])


def to_grid(atoms, size, cell, inner):
    """Put every atom on the crystal grid, counted in half cells."""
    M = 2 * np.round(size / cell).astype(int)        # grid points along each side
    step = size / M
    shift = np.angle(np.exp(2j * np.pi * atoms[inner] / step).mean(0)) / (2 * np.pi)  # where the grid starts
    best = None
    for t in itertools.product((0, 1), repeat=3):    # try each way to line the grid up and keep the best
        v = atoms / step - shift + np.array(t)
        odd = (np.abs(v / 2 - np.round(v / 2)).sum(1) > np.abs((v - 1) / 2 - np.round((v - 1) / 2)).sum(1)).astype(int)
        g = 2 * np.round((v - odd[:, None]) / 2) + odd[:, None]  # corner atoms are all even, center atoms are all odd
        miss = np.abs(v - g).max(1)[inner].mean()    # how far atoms sit from their grid points
        if best is None or miss < best[0] - 1e-9:
            best = (miss, np.mod(g.astype(int), M))
    return best[1], M


def load(run, T):
    """Missing atoms, extra atoms, the metal and its outer layer, all on the grid."""
    before, size, wraps = read(run / "ref.dump")
    after, _, _ = read(run / "final.dump")
    if wraps.all():                                  # the box repeats in every direction
        wrap, tree_box, full = (lambda q: np.mod(q, size - 1e-6)), size, size
    else:                                            # a strand with open sides
        wrap, tree_box = (lambda q: np.where(wraps, np.mod(q, size - 1e-6), q)), np.where(wraps, size, 0)
        full = np.where(wraps, size, np.round(size / SPACING[T]) * SPACING[T])
    a, b = wrap(before), wrap(after)
    tree = cKDTree(a, boxsize=tree_box)
    far, spot = tree.query(b, workers=-1)            # which starting spot is each atom closest to now?
    count = np.bincount(spot[far < 3], minlength=len(a))  # atoms on each spot: 0 = missing, 2 = one extra
    inner = tree.query_ball_point(a, 3.8, return_length=True, workers=-1) == 15  # atoms with all 14 neighbors
    g, M = to_grid(a, full, SPACING[T], inner)
    metal = np.zeros(tuple(M), bool); metal[tuple(g.T)] = True
    outer = metal & (sum(np.roll(metal, -d, (0, 1, 2)).astype(np.int8) for d in NN) < 8)  # missing a neighbor = outer layer
    return dict(M=M, metal=metal, outer=outer, gaps=g[count == 0], extra=np.repeat(g[count > 1], count[count > 1] - 1, axis=0))


def open_dent(s):
    """True for gaps that touch a missing surface atom, directly or through other gaps."""
    v, M = s["gaps"], s["M"]
    if len(v) == 0:
        return np.zeros(0, bool)
    d = np.abs((v[:, None] - v[None] + M // 2) % M - M // 2)  # distance between every pair of gaps
    n, group = connected_components(coo_matrix((d == 1).all(2)))  # gaps right next to each other are one group
    opened = np.zeros(n, bool); opened[group[s["outer"][tuple(v.T)]]] = True
    return opened[group]


def centered(gaps, extra, M):
    """Shift a hit so its middle is at zero, staying on real atom sites."""
    both = np.vstack([gaps, extra])
    mid = np.angle(np.exp(2j * np.pi * both / M).mean(0)) / (2 * np.pi) * M  # average position in a box that wraps around
    c = both[((np.abs((both - mid + M / 2) % M - M / 2)) ** 2).sum(1).argmin()]  # the defect closest to the middle
    move = lambda d: (d - c + M // 2) % M - M // 2
    return move(gaps), move(extra), c


def main():
    old = json.load(open(ROOT / "data/mason_hits.json"))
    depth = {int(r["run"][-2:]): float(r["depth_nm"]) for r in csv.DictReader(open(ROOT / "data/md_multi_cascades.csv")) if "09_near_surface" in r["run"]}
    ideal = strands(126, 5.0)                        # the 10 nm strand shape
    jobs = []
    for T in (300, 900):
        jobs += [("solid", T, k, f"10_compare/solid{k:02d}_{T}K", None) for k in range(1, 13)]
        jobs += [("strand20", T, k, f"10_compare/pore{k:02d}_{T}K", depth[k]) for k in range(1, 13)]
    for T in (300, 900):
        jobs += [("strand10", T, k, f"12_mason_rerun/latticeA{k}_{T}K", 5.0) for k in range(1, 5)]
        jobs += [("cross10", T, k, f"12_mason_rerun/latticeB{k}_{T}K", None) for k in range(1, 5)]
    hits = []
    for kind, T, k, folder, start in jobs:
        s = load(ROOT / "lammps" / folder, T)
        keep = ~s["outer"][tuple(s["gaps"].T)]       # leave out the outermost layer
        extra = s["extra"][~s["outer"][tuple(s["extra"].T)]]
        dent, gaps, shift = open_dent(s), s["gaps"][keep], np.zeros(3, int)
        if kind.endswith("10"):                      # line the box up with the ideal shape
            shift = next(np.array(t) for t in itertools.product((0, 1, -1, 63, 62, 64), (0, 1, -1), (0, 1, -1))
                         if np.array_equal(np.roll(s["metal"], t, (0, 1, 2)), ideal))
        v, e, c = centered((gaps + shift) % s["M"], (extra + shift) % s["M"], s["M"])
        hits.append(dict(type=kind, T=T, run=k, hit=1, depth_nm=start, vac=v.tolist(), sia=e.tolist(), centre=c.tolist(), box=s["M"].tolist(),
                         top_layer=int((~keep).sum()), dent=int(dent[keep].sum()), in_dent=dent[keep].astype(int).tolist(), id=f"{kind}_{T}K_run{k}_hit1"))
        print(f"{folder:<34}{len(v):>4} missing {len(e):>4} extra", flush=True)
    hits += [h for h in old if h["type"] == "grain20"]  # keep the nanocrystalline ones
    json.dump(hits, open(ROOT / "data/mason_hits.json", "w"), separators=(",", ":"))
    print(f"Saved {len(hits)} hits in data/mason_hits.json")


if __name__ == "__main__":
    main()
