"""
count_hits.py: counts the missing atoms each hit left behind, the same way for solid, sponge and nanocrystalline tungsten.

How it works, for every run folder with ref.dump (before) and final.dump (after):
  - every atom in the "after" picture is matched to the closest spot in the "before" picture
  - a spot with nobody on it is a missing atom, a spot with two atoms has an extra one
  - normal tungsten atoms have 14 close neighbors, so groups of atoms with a different number mark a surface or a grain edge
  - only spots more than 5 angstroms from an edge count as "inside"
  - if a box had more than one hit, each missing atom goes to the closest start point

Usage: python scripts/count_hits.py                                         (the 72-hit comparison)
       python scripts/count_hits.py lammps/11_real_hits data/real_hits.csv  (any other batch)
"""
import csv                                                       # reads and writes tables
import re                                                        # picks the name apart
import sys                                                       # reads what you typed
from pathlib import Path                                         # file paths
import numpy as np                                               # number tools
from scipy.spatial import cKDTree                                # fast nearest-neighbor search

CLOSE = 3.8                                                      # angstroms: catches the 14 close neighbors and nobody else
SKIN = 5.0                                                       # angstroms: closer than this to an edge does not count as inside
NAMES = {"solid": "solid", "pore": "20 nm strand", "grains": "nanocrystalline",
         "latticeA": "10 nm strand", "latticeB": "10 nm crossing", "sponge": "random sponge"}  # folder name -> plain name


def read(path):
    """Read one LAMMPS picture: positions, box size, and which directions repeat."""
    raw = Path(path).read_bytes()                                # whole file
    k = raw.index(b"\n", raw.index(b"ITEM: ATOMS")) + 1          # where the atoms start
    head = raw[:k].split(b"\n")                                  # the lines above them
    box = np.array([[float(v) for v in l.split()[:2]] for l in head[5:8]])  # box edges
    repeats = np.array([w == b"pp" for w in head[4].split()[3:6]])  # pp means the box repeats that way
    t = np.array(raw[k:].split(), float).reshape(-1, 5)          # id, type, x, y, z
    return t[np.argsort(t[:, 0]), 2:5] - box[:, 0], box[:, 1] - box[:, 0], repeats


def count(folder):
    """Missing and extra atoms for each hit in this folder."""
    before, box, repeats = read(folder / "ref.dump")             # the metal just before the hit
    after = read(folder / "final.dump")[0]                       # the metal 20 ps later
    size = np.where(repeats, box, 0)                             # 0 tells scipy that this direction does not repeat
    fix = lambda p: np.where(repeats, np.mod(p, box - 1e-6), p)  # put every atom inside the box
    before, after = fix(before), fix(after)
    tree = cKDTree(before, boxsize=size)                         # for finding neighbors quickly
    odd = tree.query_ball_point(before, CLOSE, return_length=True, workers=-1) - 1 != 14  # wrong number of neighbors
    near = tree.query(before, k=15, workers=-1)[1][:, 1:]        # the 14 closest atoms
    edge = odd & (odd[near].sum(1) >= 5)                         # a real edge has several odd atoms together
    inside = cKDTree(before[edge], boxsize=size).query(before, workers=-1)[0] > SKIN if edge.any() else np.ones(len(before), bool)
    gap, spot = tree.query(after, workers=-1)                    # closest old spot for every atom
    there = np.bincount(spot[gap < 3.0], minlength=len(before))  # how many atoms sit on each spot
    points = [l.split() for l in open(folder / "points.txt") if not l.startswith("#")]  # where the hits started
    P = fix(np.array([[float(v) for v in p[1:4]] for p in points]))

    def share(spots):
        """Give each spot to the closest hit."""
        d = before[spots][None] - P[:, None]                     # distance to every start point
        d -= np.where(repeats, box * np.round(d / box), 0)       # the short way around
        return np.bincount(np.argmin((d**2).sum(2), 0), minlength=len(P)) if len(spots) else np.zeros(len(P), int)

    extra = np.where((there > 1) & inside)[0]                    # spots with more than one atom
    return share(np.where((there == 0) & inside)[0]), share(np.repeat(extra, there[extra] - 1)), share(np.where((there == 0) & ~inside)[0])


if __name__ == "__main__":
    base = Path(sys.argv[1] if len(sys.argv) > 1 else "lammps/10_compare")  # folder with the runs
    out = Path(sys.argv[2] if len(sys.argv) > 2 else "data/mason_compare.csv")  # table to write
    rows = []                                                    # one row per hit
    for d in sorted(p.parent for p in base.glob("*/final.dump")):  # every finished run
        kind, number, temp = re.match(r"([A-Za-z]+?)(\d+)_(\d+)K", d.name).groups()  # solid01_300K -> solid, 01, 300
        missing, extra, skin = count(d)                          # count it
        for h, (m, e, s) in enumerate(zip(missing, extra, skin), 1):
            rows.append([NAMES.get(kind, kind), int(temp), int(number), h, m, e, s])  # save each hit
        print(f"{d.name:<16} missing inside {list(map(int, missing))}", flush=True)  # show progress
    with open(out, "w", newline="") as f:                        # write the table
        w = csv.writer(f)
        w.writerow(["type", "temperature_K", "run", "hit_in_box", "missing_inside", "extra_inside", "missing_at_edge"])
        w.writerows(rows)
    print()                                                      # then a short summary
    for key in dict.fromkeys((r[0], r[1]) for r in rows):
        v = [r[4] for r in rows if (r[0], r[1]) == key]          # missing atoms for this type and temperature
        print(f"{key[0]:<16}{key[1]} K: {len(v)} hits, {np.mean(v):.1f} missing on average, worst {max(v)}")
    print(f"saved {out}")
