"""
build_rerun.py: rebuilds the two older sponge structures so they can be hit again with the Mason 2017 force model.

  lattice  10 nm strands crossing in a 20 nm box, same shape as 05_lattice
             site A = the hit starts in the middle of a strand, site B = where the strands cross
  sponge   the random 40 nm sponge from 08_sponge, with the same four hits

Only the atom spacing changes, because the Mason model likes a slightly different size than the old one.

Usage: python scripts/build_rerun.py lattice --site A --temp 300 --out lammps/12_mason_rerun/latticeA1_300K
       python scripts/build_rerun.py sponge           --temp 300 --out lammps/12_mason_rerun/sponge1_300K
"""
import argparse                                                  # reads the options you type
import sys                                                       # lets me import a script that sits next to this one
from pathlib import Path                                         # file paths
import numpy as np                                               # number tools

sys.path.insert(0, str(Path(__file__).parent))                   # look in this folder
import build_three as three                                      # reuse the crystal builder and the file writers

N = 63                                                           # box size in lattice cells (20 nm)
R = 50.0                                                         # strand radius in angstroms, so strands are 10 nm wide
OLD = Path(__file__).parent.parent / "lammps/08_sponge/L40_lam16_seed1"  # the sponge you already ran
OLD_SPACING = 3.1648                                             # atom spacing of the old force model


def lattice(a):
    A = three.SPACING[a.temp]                                    # atom spacing at this temperature
    pos, L = three.bcc(N, N, N, A), N * A                        # solid block, and its width
    d = pos - L / 2                                              # distance from the middle in x, y and z
    in_x = d[:, 1] ** 2 + d[:, 2] ** 2 <= R**2                   # inside the strand that runs along x
    in_y = d[:, 0] ** 2 + d[:, 2] ** 2 <= R**2                   # inside the strand that runs along y
    in_z = d[:, 0] ** 2 + d[:, 1] ** 2 <= R**2                   # inside the strand that runs along z
    pos = pos[in_x | in_y | in_z]                                # keep atoms that are in any strand
    if a.site == "A":                                            # slide everything half a box, so the
        pos[:, 0] = (pos[:, 0] + L / 2) % L                      # middle of a strand sits at the box center
    k = int(np.argmin(np.linalg.norm(pos - L / 2, axis=1)))      # atom closest to the center gets hit
    info = f"10 nm strands, site {a.site}, {a.temp} K"
    return pos, [L] * 3, [k + 1], pos[[k]], [f"site{a.site}"], info


def sponge(a):
    f = three.SPACING[a.temp] / OLD_SPACING                      # how much to stretch the old structure
    lines = open(OLD / "data.W").read().split("\n")              # the old atoms
    n = int(next(l for l in lines if l.endswith(" atoms")).split()[0])  # how many there are
    L = float(next(l for l in lines if l.endswith("xhi")).split()[1]) * f  # new box width
    s = next(i for i, l in enumerate(lines) if l.startswith("Atoms")) + 2  # first atom line
    t = np.array([l.split()[:5] for l in lines[s:s + n]], float)  # id, type, x, y, z
    pos = t[np.argsort(t[:, 0]), 2:5] * f                        # in id order, stretched
    old = [l.split() for l in open(OLD / "points.txt") if not l.startswith("#")]  # the old start points
    ids = [int(p[0]) for p in old]                               # same atoms get hit
    info = f"40 nm random sponge, 4 hits, {a.temp} K"
    return pos, [L] * 3, ids, pos[[i - 1 for i in ids]], ["sponge"] * len(ids), info


if __name__ == "__main__":
    ap = argparse.ArgumentParser()                               # set up the options
    ap.add_argument("kind", choices=["lattice", "sponge"])
    ap.add_argument("--site", choices=["A", "B"], default="A", help="A = middle of a strand, B = where strands cross")
    ap.add_argument("--temp", type=int, default=300, choices=[300, 900], help="temperature in K")
    ap.add_argument("--out", type=Path, required=True, help="folder to write")
    a = ap.parse_args()                                          # read them
    pos, box, ids, P, labels, info = {"lattice": lattice, "sponge": sponge}[a.kind](a)  # build the one you asked for
    three.write_data(a.out, pos, box, info)                      # save the atoms
    three.write_setup(a.out, ids, P, labels, box, True, info)    # save the start points and groups
    print(f"{info}: {len(pos):,} atoms")                         # say what was built
