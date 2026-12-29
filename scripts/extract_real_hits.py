#!/usr/bin/env python3
"""
Turn the 40 keV hits into one small file, data/real_hits.json, that kmc_mason.py reads.

Same idea as extract_hits.py, with one difference: these hits are almost as wide as a 20 nm strand, so every strand hit
is saved with its position across the strand. kmc_mason.py then drops it in that same place.
Solid and 20 nm strands only. Nanocrystalline hits would need every grain on its own grid, which this doesn't do.

Usage: python scripts/extract_real_hits.py           (needs numpy and scipy, and the big LAMMPS files)
"""
import json                                          # saves the hits
import re                                            # reads the folder names
from pathlib import Path                             # file paths

import numpy as np                                   # number and array tools

from extract_hits import centered, load, open_dent   # shared with the 10 keV hits

ROOT = Path(__file__).resolve().parent.parent        # the repo folder


def center_line(metal):
    """The atom column in the middle of the strand, in grid steps."""
    x, y = (np.where(metal.any(axis=(1, 2)))[0], np.where(metal.any(axis=(0, 2)))[0])  # columns that hold metal
    c = np.array([(x.min() + x.max()) / 2, (y.min() + y.max()) / 2])  # halfway between the two edges
    assert np.allclose(c, np.round(c)), f"the middle is not on the grid: {c}"
    return c.astype(int)


def main():
    hits = []
    for run in sorted(p.parent for p in (ROOT / "lammps/11_real_hits").glob("*/final.dump")):  # every finished run
        kind, number, T = re.match(r"([a-z]+)(\d+)_(\d+)K", run.name).groups()  # pore04_900K -> pore, 04, 900
        if kind == "grains":
            continue                                 # not handled here
        s = load(run, int(T))                        # everything on the crystal grid
        keep = ~s["outer"][tuple(s["gaps"].T)]       # leave out the outermost layer
        gaps, extra, dent = s["gaps"][keep], s["extra"][~s["outer"][tuple(s["extra"].T)]], open_dent(s)[keep]
        if kind == "solid":
            v, e, _ = centered(gaps, extra, s["M"])  # measured from the middle of the hit
        else:
            cx, cy = center_line(s["metal"])         # measured from the center line of the strand
            assert (cx - cy) % 2 == 0
            c = np.array([cx, cy, cx % 2])           # a real atom site, so shifted atoms still land on real sites
            v, e = gaps - c, extra - c
            z = np.angle(np.exp(2j * np.pi * v[:, 2] / s["M"][2]).mean()) / (2 * np.pi) * s["M"][2]  # middle of the hit along the strand
            for q in (v, e):                         # the strand repeats, so take the short way around
                q[:, 2] = (q[:, 2] - 2 * round(z / 2) + s["M"][2] // 2) % s["M"][2] - s["M"][2] // 2
        hits.append(dict(type="solid" if kind == "solid" else "strand20", T=int(T), run=int(number), energy_keV=40, on_strand=kind == "pore",
                         vac=v.tolist(), sia=e.tolist(), in_dent=dent.astype(int).tolist()))
        print(f"{run.name:<14}{len(v):>4} missing ({int(dent.sum())} in a crater) {len(e):>4} extra", flush=True)
    json.dump(hits, open(ROOT / "data/real_hits.json", "w"), separators=(",", ":"))
    print(f"Saved {len(hits)} hits in data/real_hits.json")


if __name__ == "__main__":
    main()
