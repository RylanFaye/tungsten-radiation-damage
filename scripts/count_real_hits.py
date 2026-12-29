#!/usr/bin/env python3
"""
Count what the 40 keV hits left behind (lammps/11_real_hits) in solid, 20 nm strand and nanocrystalline tungsten.

Big hits do two things that fool a simple count, so this looks out for both:
  - in a strand, a hit can blow a crater in the side. A crater is open to the outside, so it isn't a buried gap.
    Gaps that touch a missing surface atom, directly or through other gaps, are counted as crater instead.
  - in nanocrystalline tungsten, a hit can move a grain edge. The crystal there turns, so old spots look empty.
    Spots where most of the neighborhood moved, and everything within 5 angstroms of them, are left out.

Usage: python scripts/count_real_hits.py             (needs numpy and scipy, and the big LAMMPS files)
"""
import csv                                           # saves the table
import re                                            # picks the folder name apart
from collections import defaultdict                  # groups the runs
from pathlib import Path                             # file paths

import numpy as np                                   # number and array tools
from scipy.sparse import coo_matrix                  # used to find touching gaps
from scipy.sparse.csgraph import connected_components  # groups touching gaps
from scipy.spatial import cKDTree                    # quickly finds the closest atom

from extract_hits import load, open_dent, read       # shared with the 10 keV hits

ROOT = Path(__file__).resolve().parent.parent        # the repo folder
SKIN = 5.0                                           # angstroms: closer than this to a grain edge does not count as inside
NAMES = {"solid": "solid", "pore": "20 nm strand", "grains": "nanocrystalline"}  # folder name -> plain name


def biggest(gaps, M):
    """Size of the biggest group of touching gaps."""
    if len(gaps) == 0:
        return 0
    d = np.abs((gaps[:, None] - gaps[None] + M // 2) % M - M // 2)  # distance between every pair of gaps
    return int(np.bincount(connected_components(coo_matrix((d == 1).all(2)))[1]).max())


def one_crystal(run, T):
    """Solid or a strand: buried gaps, crater, biggest buried group, extra atoms, atoms that flew off."""
    s = load(run, T)                                 # everything on the crystal grid
    top = s["outer"][tuple(s["gaps"].T)]             # gaps in the outermost layer
    dent = open_dent(s)                              # gaps joined to a hole in the surface
    extra = s["extra"][~s["outer"][tuple(s["extra"].T)]]  # extra atoms under the outermost layer
    lost = int(s["metal"].sum()) - len(read(run / "final.dump")[0])  # atoms that left for good
    return int((~dent).sum()), int((dent & ~top).sum()), biggest(s["gaps"][~dent], s["M"]), len(extra), lost


def many_crystals(run):
    """Nanocrystalline: gaps inside grains, leaving out places where a grain edge moved."""
    before, size, _ = read(run / "ref.dump")         # just before the hit
    after, _, _ = read(run / "final.dump")           # 25 ps later
    a, b = np.mod(before, size - 1e-6), np.mod(after, size - 1e-6)
    tree = cKDTree(a, boxsize=size)
    odd = tree.query_ball_point(a, 3.8, return_length=True, workers=-1) - 1 != 14  # wrong number of close neighbors
    near = tree.query(a, k=15, workers=-1)[1][:, 1:]  # the 14 closest atoms
    edge = odd & (odd[near].sum(1) >= 5)             # a real grain edge has several odd atoms together
    inside = cKDTree(a[edge], boxsize=size).query(a, workers=-1)[0] > SKIN
    far, spot = tree.query(b, workers=-1)            # which old spot is each atom closest to now?
    count = np.bincount(spot[far < 3], minlength=len(a))
    moved = cKDTree(b, boxsize=size).query(a, workers=-1)[0] > 1.0  # spots with no atom within 1 angstrom
    check = np.where(moved & inside)[0]
    share = np.array([moved[j].mean() for j in tree.query_ball_point(a[check], 5.5, workers=-1)])  # how much of the neighborhood moved too
    turned = check[share > 0.4] if len(check) else check  # most of it moved, so the crystal there turned
    good = inside & (cKDTree(a[turned], boxsize=size).query(a, workers=-1)[0] > SKIN if len(turned) else True)
    return int(((count == 0) & good).sum()), 0, "", int((count[good & (count > 1)] - 1).sum()), len(turned)


def main():
    rows, groups = [], defaultdict(list)
    for run in sorted(p.parent for p in (ROOT / "lammps/11_real_hits").glob("*/final.dump")):  # every finished run
        kind, number, T = re.match(r"([a-z]+)(\d+)_(\d+)K", run.name).groups()  # pore04_900K -> pore, 04, 900
        if kind == "grains":
            gaps, crater, group, extra, turned = many_crystals(run); lost = 0
        else:
            gaps, crater, group, extra, lost = one_crystal(run, int(T)); turned = ""
        rows.append([NAMES[kind], int(T), int(number), gaps, crater, group, extra, lost, turned])
        groups[NAMES[kind], int(T)].append((gaps, crater))
        print(f"{run.name:<14}{gaps:>4} gaps" + (f", crater of {crater}, {lost} atoms flew off" if crater or lost else "") + (f", {turned} spots turned with a grain edge" if turned else ""), flush=True)
    with open(ROOT / "data/real_hits.csv", "w", newline="") as f:
        csv.writer(f).writerows([["type", "temperature_K", "run", "buried_gaps", "crater_atoms_under_top_layer", "biggest_buried_group",
                                  "extra_atoms", "atoms_flew_off", "spots_turned_by_grain_edge"]] + rows)
    print("\nBuried gaps per 40 keV hit")
    for (name, T), v in groups.items():
        g = [x[0] for x in v]
        print(f"  {name:<16}{T} K: {np.mean(g):.1f} on average, {min(g)} to {max(g)}, {len(g)} hits" + (f", craters of 50 or more: {sum(x[1] >= 50 for x in v)}" if name == "20 nm strand" else ""))
    print("Saved data/real_hits.csv")


if __name__ == "__main__":
    main()
