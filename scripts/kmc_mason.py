#!/usr/bin/env python3
"""
Vacancy build-up in tungsten using the new hits (Mason 2017 force model). Same fast C code as kmc_fast.py (kmc_fast.c).

The hits come from data/mason_hits.json, so you don't need the big LAMMPS files. Every hit is stored as a list of
missing atoms and extra atoms, in half lattice steps from the middle of the hit.

Systems
  solid     solid tungsten, 1000 nm grains, 24 hits
  strand10  10 nm strands crossing every 20 nm, hits anywhere (16 hits, half in strands and half where they cross)
  network   the same shape, but hits only at the two spots the MD used
  strand20  20 nm strands crossing every 40 nm, hits anywhere. Spots within 5 nm of a surface use the MD hits that
            started that close to a surface. Deeper spots use the deeper strand hits and the solid ones.
  grains20  nanocrystalline: 20 nm cubes of crystal. A gap or extra atom that reaches a grain edge is gone.
  straight20  one straight 20 nm strand, the same shape the MD used. 10 keV hits land anywhere. 40 keV hits are almost
            as wide as the strand, so they land where the MD put them (turned, flipped or moved along the strand).

Usage
  python scripts/kmc_mason.py                              # ion-beam speed, 4 repeats (~1 hour on 8 cores)
  python scripts/kmc_mason.py --rates 1e-5 1e-7 --seeds 1 2 --out data/kmc_mason_slow.csv
  python scripts/kmc_mason.py --hit-temps 900              # only use the hits made at 900 K
  python scripts/kmc_mason.py --buried-only                # leave out gaps that are part of an open dent in the surface
  python scripts/kmc_mason.py --hop-energy 1.85            # make gaps harder to move (measurements range from about 1.7 to 1.85 eV)
  python scripts/kmc_mason.py --hits data/real_hits.json --energy 40 --systems solid straight20 --buried-only --even-temps --out data/kmc_real_hits.csv  # 40 keV hits
  python scripts/kmc_mason.py --escape 30                  # let loose atoms travel 30 nm before they count as gone (this one matters a lot when cold)
"""
import argparse                                      # reads the options you type
import csv                                           # saves tables
import ctypes                                        # lets Python call the C code
import itertools                                     # makes all the combinations
import json                                          # reads the hits
import tempfile                                      # place for a temporary copy of the C code
import time                                          # timing
from collections import Counter                      # counts the hits
from concurrent.futures import ThreadPoolExecutor, as_completed  # runs several jobs at once
from pathlib import Path                             # file paths

import numpy as np                                   # number and array tools

import kmc_fast                                      # reuses the compiler, the runner and the 5 nm surface marker

HITS = Path(__file__).resolve().parent.parent / "data/mason_hits.json"  # the new hits
TEMPS = [600, 700, 750, 800, 850, 900, 950, 1000, 1050]  # temperatures in kelvin
STEP = 0.3165 / 2                                    # one grid step in nm (half the tungsten lattice)
NN = np.array(list(itertools.product((-1, 1), repeat=3)))  # the 8 closest neighbors of an atom


def crystal(M):
    """Every tungsten site in a box M grid steps wide."""
    x, y, z = np.meshgrid(*[np.arange(M)] * 3, indexing="ij", sparse=True)  # grid positions
    return (x % 2 == y % 2) & (y % 2 == z % 2)       # corner atoms are all even, center atoms are all odd


def strands(M, radius_nm):
    """Round strands along x, y and z that cross in the middle of the box."""
    d = (np.arange(M) - M / 2) * STEP                # distance from the middle in nm
    x, y, z = np.meshgrid(d, d, d, indexing="ij", sparse=True)
    r = np.minimum(np.minimum(x**2 + y**2, y**2 + z**2), x**2 + z**2)  # squared distance to the closest strand center line
    return crystal(M) & (r <= radius_nm**2 + 1e-9)   # keep sites inside a strand


def surface_of(metal):
    """Sites that are missing at least one of their 8 closest neighbors."""
    n = sum(np.roll(metal, tuple(-d), (0, 1, 2)).astype(np.int8) for d in NN)  # count neighbors
    return metal & (n < 8)


def grain_edges(metal):
    """Three flat walls through the box, so it repeats as 20 nm cubes of crystal."""
    M = metal.shape[0]
    wall = np.zeros_like(metal)                      # start with no walls
    wall[:2], wall[:, :2], wall[:, :, :2] = True, True, True  # two grid steps thick, so nothing hops through
    return metal & wall


def pick(hits, kind, buried=False):
    """The (missing, extra) lists for one kind of hit."""
    out = []
    for h in hits:
        if h["type"] == kind:
            v, s = (np.array(h[k], int).reshape(-1, 3) for k in ("vac", "sia"))  # missing atoms, extra atoms
            if buried:                               # drop gaps that belong to an open dent
                v = v[~np.array(h["in_dent"], bool)] if len(v) else v
            out.append((v, s))
    return out


def straight_strand(M, radius_nm):
    """One round strand along z, through the middle of the box."""
    d = (np.arange(M) - M / 2) * STEP                # distance from the middle in nm
    x, y, _ = np.meshgrid(d, d, d, indexing="ij", sparse=True)
    return crystal(M) & (x**2 + y**2 <= radius_nm**2 + 1e-9)  # keep sites inside the strand


def build(name, hits, buried, energy):
    """Everything the C code needs for one system."""
    solid = pick(hits, "solid")                      # hits in solid tungsten
    ops, near, grain, mode = [], None, 1000.0, 1     # symmetry moves, surface zone, grain size in nm, hits anywhere
    if name == "solid":
        metal = crystal(96 if energy <= 10 else 160)  # 15 nm box for 10 keV hits, 25 nm for bigger ones, like the MD
        surface = np.zeros_like(metal)               # no surfaces
        cascades, deep, mode = solid, len(solid), 0
    elif name in ("strand10", "network"):
        metal = strands(126, 5.0)                    # 20 nm box, strands 10 nm wide
        surface = surface_of(metal)
        cascades = pick(hits, "strand10", buried) + pick(hits, "cross10", buried)
        deep = len(cascades)
        if name == "network":                        # hits only where the MD put them
            mode, M, cascades = 0, 126, []
            for h in hits:
                if h["type"] in ("strand10", "cross10"):
                    v, s = pick([h], h["type"], buried)[0]
                    c = np.array(h["centre"])        # where the middle of the hit was in the MD box
                    cascades.append(((v + c) % M, (s + c) % M))
            deep = len(cascades)
            sites = np.argwhere(metal)               # moves that leave the shape unchanged
            ops = [np.concatenate(o) for o in kmc_fast.moves(M) if kmc_fast.fits(sites, metal, o, M)]
    elif name == "strand20":
        metal = strands(252, 10.0)                   # 40 nm box, strands 20 nm wide
        surface = surface_of(metal)
        mine = [h for h in hits if h["type"] == "strand20"]
        deep_hits = solid + pick([h for h in mine if h["depth_nm"] >= 5], "strand20", buried)  # started deeper than 5 nm
        near_hits = pick([h for h in mine if h["depth_nm"] < 5], "strand20", buried)  # started within 5 nm of the surface
        cascades, deep = deep_hits + near_hits, len(deep_hits)
        near = kmc_fast.near_surface(metal, int(round(5 / STEP)))  # marks the outer 5 nm
    elif name == "straight20":
        M = 256                                      # 41 nm box
        metal = straight_strand(M, 10.0)             # one strand 20 nm wide
        surface = surface_of(metal)
        mine = [h for h in hits if h["type"] == "strand20"]
        if mine[0].get("on_strand"):                 # hits saved with their place in the strand
            cascades, mode = pick(mine, "strand20", buried), 0
            deep = len(cascades)
            ops = [[*p, *s, M // 2, M // 2, z] for p in ((0, 1, 2), (1, 0, 2)) for s in itertools.product((1, -1), repeat=3)
                   for z in range(0, M, 2)]          # every turn, flip and slide that leaves the strand unchanged
        else:                                        # small hits: same rule as strand20
            deep_hits = solid + pick([h for h in mine if h["depth_nm"] >= 5], "strand20", buried)
            near_hits = pick([h for h in mine if h["depth_nm"] < 5], "strand20", buried)
            cascades, deep = deep_hits + near_hits, len(deep_hits)
            near = kmc_fast.near_surface(metal, int(round(5 / STEP)))
    else:                                            # grains20
        metal = crystal(126)                         # 20 nm box
        surface = grain_edges(metal)                 # its walls act as grain edges
        cascades = pick(hits, "grain20")
        deep, grain = len(cascades), 0.0             # the walls are the grain edges, so no extra ones
    M = metal.shape[0]
    grid = metal.astype(np.uint8) | (surface.astype(np.uint8) << 1)  # 1 = metal, 2 = surface or grain edge
    near = np.zeros((M, M, M), np.uint8) if near is None else near.astype(np.uint8)
    print(f"  {name}: {metal.sum():,} atoms, gaps per hit {[len(c[0]) for c in cascades]}")
    ops = np.array(ops if len(ops) else np.zeros((0, 9)), np.int32)
    return dict(M=M, h=STEP * 10, grid=grid, vac=kmc_fast.pack([c[0] for c in cascades]), sia=kmc_fast.pack([c[1] for c in cascades]),
                n=len(cascades), deep=deep, ops=ops, mode=mode, near=near, grain=grain)


def compile_c(hop_energy, escape_nm, energy):
    """Compile kmc_fast.c with your hop energy, hit energy and distance before a loose atom counts as gone."""
    code = (kmc_fast.HERE / "kmc_fast.c").read_text()  # the C code as text
    assert "EM_V = 1.7," in code and "(150.0 / h) * (150.0 / h)" in code  # make sure the parts to change are there
    far = f"({escape_nm * 10:.1f} / h)"              # the C code uses angstroms, 10 per nm
    code = code.replace("(150.0 / h) * (150.0 / h)", f"{far} * {far}")
    assert code.count("(0.8 * 10000 / 180.0)") == 1  # atoms knocked out by one 10 keV hit
    code = code.replace("(0.8 * 10000 / 180.0)", f"(0.8 * {energy * 1000:.1f} / 180.0)")  # bigger hits do more damage, so fewer are needed
    folder = Path(tempfile.mkdtemp())                # work on a copy, so the real file never changes
    (folder / "kmc_fast.c").write_text(code.replace("EM_V = 1.7,", f"EM_V = {hop_energy},"))
    kmc_fast.HERE = folder                           # point the compiler at the copy
    return kmc_fast.compile_c()


def run(lib, s, rate, T, eb, seed, dose, max_steps):
    """One simulation. Returns the build-up curve, the counts, if it stopped early, and where the gaps are at the end."""
    grid = s["grid"].copy()                          # each run gets its own copy
    curve, count, tot = np.zeros(400), ctypes.c_int(0), np.zeros(10, np.int64)  # space for the answers
    ptr = lambda x: x.ctypes.data_as(ctypes.c_void_p)  # hands an array to C
    d, i, l = ctypes.c_double, ctypes.c_int, ctypes.c_int64  # number types C understands
    early = lib.simulate(i(s["M"]), ptr(grid), d(s["h"]), i(s["n"]), ptr(s["vac"][0]), ptr(s["vac"][1]), ptr(s["sia"][0]), ptr(s["sia"][1]),
                         i(s["deep"]), i(len(s["ops"])), ptr(s["ops"]), i(s["mode"]), ptr(s["near"]),
                         d(T), d(rate), d(dose), d(s["grain"]), d(eb), ctypes.c_uint64(seed), l(int(max_steps)),
                         i(60), ptr(curve), ctypes.byref(count), ptr(tot))
    return curve[:2 * count.value].reshape(-1, 2), tot, early, np.argwhere(grid & 4).astype(np.int16)  # 4 marks a gap


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--systems", nargs="*", default=["solid", "grains20", "strand20", "strand10", "network"])
    ap.add_argument("--temps", nargs="*", type=float, default=TEMPS)
    ap.add_argument("--eb", nargs="*", type=float, default=[0.0, 0.3], help="how strongly gaps stick together, eV per bond")
    ap.add_argument("--seeds", nargs="*", type=int, default=[1, 2, 3, 4])
    ap.add_argument("--rates", nargs="*", type=float, default=[1e-3], help="dpa per second (ion beam 1e-3, reactor 1e-7)")
    ap.add_argument("--dose", type=float, default=0.1, help="dpa")
    ap.add_argument("--hit-temps", nargs="*", type=int, default=[300, 900], help="use hits made at these temperatures")
    ap.add_argument("--even-temps", action="store_true", help="use hits from each temperature equally often, even if one has more hits")
    ap.add_argument("--buried-only", action="store_true", help="leave out gaps that are part of an open dent")
    ap.add_argument("--hop-energy", type=float, default=1.7, help="energy for a gap to hop to the next spot, eV")
    ap.add_argument("--escape", type=float, default=15.0, help="how far a loose atom goes before it counts as gone, nm")
    ap.add_argument("--energy", type=float, default=10.0, help="energy of each hit in keV, must match the hits file")
    ap.add_argument("--keep", type=Path, help="folder to save where every gap is at the end of each run")
    ap.add_argument("--max-steps", type=float, default=1e11, help="a run stops early if it needs more hops than this")
    ap.add_argument("--jobs", type=int, default=8, help="how many to run at once")
    ap.add_argument("--hits", type=Path, default=HITS)
    ap.add_argument("--out", default="data/kmc_mason.csv")
    a = ap.parse_args()

    lib = compile_c(a.hop_energy, a.escape, a.energy)          # turn the C code into something Python can call
    hits = [h for h in json.load(open(a.hits)) if h["T"] in a.hit_temps]  # the hits to use
    print(f"{len(hits)} hits loaded")
    if a.even_temps:                                 # repeat the hits of the smaller group so cold and hot ones count the same
        n = Counter((h["type"], h["T"]) for h in hits)  # hits per kind and temperature
        most = {kind: max(v for (k, _), v in n.items() if k == kind) for kind, _ in n}  # the bigger group of each kind
        hits = [h for h in hits for _ in range(round(most[h["type"]] / n[h["type"], h["T"]]))]
        print("after evening out:", dict(Counter((h["type"], h["T"]) for h in hits)))
    systems = {n: build(n, hits, a.buried_only, a.energy) for n in a.systems}
    todo = [(r, T, eb, n, s) for r in sorted(a.rates, reverse=True) for s in a.seeds
            for eb in sorted(a.eb) for T in sorted(a.temps) for n in a.systems]  # quick ones first
    print(f"{len(todo)} runs, {a.jobs} at a time", flush=True)
    names = ["cascades", "vac_in", "recombined", "sia_surface", "sia_escaped", "vac_surface", "vac_gb", "hops", "steps", "vac_left"]
    done, start = {}, time.time()
    final = open(a.out, "w", newline="")             # final numbers, saved as each run finishes
    build_up = open(a.out.replace(".csv", "_curves.csv"), "w", newline="")  # build-up curves
    table, curves = csv.writer(final), csv.writer(build_up)
    table.writerow(["system", "rate", "T", "eb", "seed", "finished", "dose", "appm"] + names)
    curves.writerow(["system", "rate", "T", "eb", "seed", "dose", "appm"])
    with ThreadPoolExecutor(a.jobs) as pool:         # C lets go of Python while it runs, so these really are parallel
        jobs = {}
        for r, T, eb, n, s in todo:                  # hand out the work
            jobs[pool.submit(run, lib, systems[n], r, T, eb, s, a.dose, a.max_steps)] = (n, r, T, eb, s)
        for k, job in enumerate(as_completed(jobs), 1):
            key, (curve, tot, early, gaps) = jobs[job], job.result()
            if a.keep:                               # save the final gaps, one small file per run
                a.keep.mkdir(parents=True, exist_ok=True)
                np.savez_compressed(a.keep / ("_".join(f"{x:g}" if isinstance(x, float) else str(x) for x in key) + ".npz"), gaps=gaps)
            if len(curve) == 0:                      # stopped before the first save point
                curve = np.array([[0.0, float("nan")]])
            half = curve[curve[:, 0] >= 0.75 * curve[-1, 0], 1]  # average the last quarter to smooth out the noise
            done[key] = half.mean()
            table.writerow([*key, int(not early), f"{curve[-1, 0]:.5f}", f"{done[key]:.2f}", *tot])
            curves.writerows([*key, f"{x:.6f}", f"{y:.2f}"] for x, y in curve)
            final.flush(); build_up.flush()          # make sure it's on disk
            print(f"[{k}/{len(todo)}, {(time.time() - start) / 60:.0f} min] {key[0]:<9}{key[1]:g} dpa/s {key[2]:>5.0f} K  sticking {key[3]}  "
                  f"repeat {key[4]}: {done[key]:.1f} gaps per million atoms", flush=True)
    for r in a.rates:                                # summary tables
        for eb in a.eb:
            print(f"\nGaps per million atoms, {r:g} dpa/s, sticking {eb} eV\n{'Temp':>7}" + "".join(f"{n:>12}" for n in a.systems))
            for T in a.temps:
                print(f"{T:>5.0f} K" + "".join(f"{np.mean([done[n, r, T, eb, s] for s in a.seeds]):>12.1f}" for n in a.systems))
    print(f"\nSaved {a.out} in {(time.time() - start) / 60:.1f} minutes")


if __name__ == "__main__":
    main()
