#!/usr/bin/env python3
"""
Vacancy build-up in bulk, 10 nm and 20 nm tungsten strands, using the fast C code in kmc_fast.c.
Same physics as kmc_accumulate.py. Needs a C compiler ("cc"), which comes with Apple's command line tools.

Systems
  bulk     solid tungsten (check against kmc_accumulate.py)
  network  10 nm strands  (check against kmc_accumulate.py)
  spread10 10 nm strands with cascades landing anywhere, not just the two spots the MD used
  easy20   20 nm strands, cascades anywhere, every one behaving like bulk (best case)
  mixed20  20 nm strands, cascades anywhere: within 5 nm of a surface they behave like the 10 nm
           strand cascades, deeper ones like the bulk and 20 nm cascades (more realistic)

Usage
  python scripts/kmc_fast.py                                   # full scan at the ion-beam damage rate
  python scripts/kmc_fast.py --rates 1e-3 1e-5 1e-7 --dose 0.1 # down to a reactor damage rate
  python scripts/kmc_fast.py --systems bulk network --temps 700 800   # just the check
"""
import argparse                                      # reads the options you type
import csv                                           # saves tables
import ctypes                                        # lets Python call the C code
import itertools                                     # makes all the combinations
import subprocess                                    # runs the compiler
import tempfile                                      # place for the compiled file
import time                                          # timing
from concurrent.futures import ThreadPoolExecutor, as_completed  # runs several jobs at once
from pathlib import Path                             # file paths

import numpy as np                                   # number and array tools

from kmc import NN, load_md                          # reuses your MD loader

HERE = Path(__file__).resolve().parent               # the scripts folder
BULK = [f"06_bulk10keV/seed{s}" for s in range(1, 7)]  # bulk cascades
STRUT10 = ["05_lattice/10keV_A_seed1", "05_lattice/10keV_A_seed2"]  # middle of a 10 nm strand
NODE10 = ["05_lattice/10keV_B_seed1", "05_lattice/10keV_B_seed2"]  # where 10 nm strands cross
THICK = ["07_thick_struts/10keV_seed1"]              # 20 nm strands, four cascades in one box
TEMPS = [600, 700, 750, 800, 850, 900, 950, 1000, 1050]  # temperatures in kelvin


def compile_c():
    """Turn kmc_fast.c into something Python can call."""
    lib = Path(tempfile.mkdtemp()) / "kmc_fast.so"   # where the compiled code goes
    subprocess.run(["cc", "-O3", "-shared", "-fPIC", "-o", str(lib), str(HERE / "kmc_fast.c"), "-lm"], check=True)
    return ctypes.CDLL(str(lib))                     # load it


def moves(M):
    """Every rotation, flip and half-box shift, as (order, signs, shift)."""
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            for shift in itertools.product((0, M // 2), repeat=3):
                yield np.array(perm), np.array(signs), np.array(shift)


def fits(sites, metal, op, M):
    """True if this move puts every site onto metal."""
    perm, signs, shift = op
    y = (sites[:, perm] * signs + shift) % M
    return metal[y[:, 0], y[:, 1], y[:, 2]].all()


def load_cascades(root, runs):
    """Load MD runs of one shape. Returns the shape and a list of (vacancies, interstitials), one per cascade."""
    base, cascades = None, []
    for rel in runs:
        s = load_md(root / rel)                      # compare the start and end of the MD run
        M = s["M"]
        vac, sia = s["vac"], s["sia"]
        if base is None:
            base = s                                 # first run sets the shape
        elif s["metal"].sum() < M**3 // 2:           # other runs: turn them so the metal lines up
            sites = np.argwhere(s["metal"])
            op = next(o for o in moves(M) if fits(sites, base["metal"], o, M))
            vac, sia = [(d[:, op[0]] * op[1] + op[2]) % M for d in (vac, sia)]
        vac = vac[~base["surface"][vac[:, 0], vac[:, 1], vac[:, 2]]]  # ignore gaps on the surface itself
        points = root / rel / "points.txt"
        if points.exists():                          # several cascades in one box: split them up
            hit = np.array([[float(v) for v in line.split()[1:4]] for line in open(points) if not line.startswith("#")]) / s["h"]
            def nearest(d):                          # which cascade is each defect closest to?
                gap = np.abs(d[:, None, :] - hit[None]); gap = np.minimum(gap, M - gap)
                return (gap**2).sum(-1).argmin(1)
            cascades += [(vac[nearest(vac) == k], sia[nearest(sia) == k]) for k in range(len(hit))]
        else:
            cascades.append((vac, sia))
    return base, cascades


def centered(cascade, M):
    """Shift a cascade so its middle is at zero, staying on real atom sites."""
    both = np.vstack(cascade)
    angle = np.exp(2j * np.pi * both / M).mean(0)    # average position in a box that wraps around
    mid = np.angle(angle) / (2 * np.pi) * M
    gap = np.abs((both - mid + M / 2) % M - M / 2)
    middle = both[(gap**2).sum(1).argmin()]          # the defect closest to the middle
    return tuple((d - middle + M // 2) % M - M // 2 for d in cascade)


def near_surface(metal, distance_cells):
    """Marks every site closer than this to empty space."""
    on_lattice = np.zeros_like(metal)                # fill in the grid points between atoms
    on_lattice |= metal
    for d in NN:
        on_lattice |= np.roll(metal, d, (0, 1, 2))
    for axis in range(3):
        on_lattice |= np.roll(metal, 1, axis) | np.roll(metal, -1, axis)
    near = ~on_lattice                               # start with the empty space
    for step in range(distance_cells):               # grow it one layer at a time
        grown = near.copy()
        if step % 3 == 2:                            # every third layer grows along diagonals to stay round
            for axis in range(3):
                grown |= np.roll(grown, 1, axis) | np.roll(grown, -1, axis)
        else:
            for axis in range(3):
                grown |= np.roll(near, 1, axis) | np.roll(near, -1, axis)
        near = grown
    return near


def pack(sets):
    """Put a list of defect sets into one array plus start positions, the way C wants it."""
    start = np.cumsum([0] + [len(s) for s in sets]).astype(np.int32)
    return start, np.vstack(sets).astype(np.int32).copy(order="C")


def build(name, root):
    """Everything the C code needs for one system."""
    ops, near = [], None
    if name == "bulk":                               # solid tungsten, cascades anywhere
        base, cascades = load_cascades(root, BULK)
        mode, deep = 0, len(cascades)
    elif name == "network":                          # 10 nm strands, cascades where the MD put them
        base, cascades = load_cascades(root, STRUT10 + NODE10)
        mode, deep = 0, len(cascades)
        sites = np.argwhere(base["metal"])           # moves that leave the shape unchanged
        ops = [np.concatenate(o) for o in moves(base["M"]) if fits(sites, base["metal"], o, base["M"])]
    elif name == "spread10":                         # 10 nm strands, same cascades but anywhere
        base, cascades = load_cascades(root, STRUT10 + NODE10)
        cascades = [centered(c, base["M"]) for c in cascades]
        mode, deep = 1, len(cascades)
    else:                                            # 20 nm strands, cascades anywhere
        bulk_base, bulk = load_cascades(root, BULK)
        base, thick = load_cascades(root, THICK)
        cascades = [centered(c, bulk_base["M"]) for c in bulk] + [centered(c, base["M"]) for c in thick]
        mode, deep = 1, len(cascades)
        if name == "mixed20":                        # near a surface, use the 10 nm strand cascades instead
            strut_base, strut = load_cascades(root, STRUT10)
            cascades += [centered(c, strut_base["M"]) for c in strut]
            near = near_surface(base["metal"], int(round(50 / base["h"])))  # within 5 nm
            print(f"  {100 * (near & base['metal']).sum() / base['metal'].sum():.0f}% of the metal is within 5 nm of a surface")
    M = base["M"]
    near = np.zeros((M, M, M), np.uint8) if near is None else near.astype(np.uint8)
    grid = base["metal"].astype(np.uint8) | (base["surface"].astype(np.uint8) << 1)
    print(f"  {name}: {base['metal'].sum():,} atoms, vacancies per cascade {[len(c[0]) for c in cascades]}")
    ops = np.array(ops if len(ops) else np.zeros((0, 9)), np.int32)
    return dict(M=M, h=base["h"], grid=grid, vac=pack([c[0] for c in cascades]), sia=pack([c[1] for c in cascades]),
                n=len(cascades), deep=deep, ops=ops, mode=mode, near=near)


def run(lib, s, rate, T, eb, seed, a):
    """One simulation. Returns the build-up curve and the counts."""
    grid = s["grid"].copy()                          # each job gets its own copy
    curve, count, tot = np.zeros(400), ctypes.c_int(0), np.zeros(10, np.int64)
    ptr = lambda x: x.ctypes.data_as(ctypes.c_void_p)
    d, i, l = ctypes.c_double, ctypes.c_int, ctypes.c_int64
    early = lib.simulate(i(s["M"]), ptr(grid), d(s["h"]), i(s["n"]), ptr(s["vac"][0]), ptr(s["vac"][1]), ptr(s["sia"][0]), ptr(s["sia"][1]),
                         i(s["deep"]), i(len(s["ops"])), ptr(s["ops"]), i(s["mode"]), ptr(s["near"]),
                         d(T), d(rate), d(a.dose), d(a.grain), d(eb), ctypes.c_uint64(seed), l(int(a.max_steps)),
                         i(60), ptr(curve), ctypes.byref(count), ptr(tot))
    return curve[:2 * count.value].reshape(-1, 2), tot, early


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default="lammps")
    ap.add_argument("--systems", nargs="*", default=["bulk", "network", "spread10", "easy20", "mixed20"])
    ap.add_argument("--temps", nargs="*", type=float, default=TEMPS)
    ap.add_argument("--eb", nargs="*", type=float, default=[0.0, 0.3], help="vacancy sticking energy, eV per bond")
    ap.add_argument("--seeds", nargs="*", type=int, default=[1, 2, 3])
    ap.add_argument("--rates", nargs="*", type=float, default=[1e-3], help="dpa per second (ion beam 1e-3, reactor 1e-7)")
    ap.add_argument("--dose", type=float, default=0.015, help="dpa")
    ap.add_argument("--grain", type=float, default=1000.0, help="grain size in nm (0 = no grain boundaries)")
    ap.add_argument("--max-steps", type=float, default=1e11, help="a run stops early if it needs more hops than this")
    ap.add_argument("--jobs", type=int, default=8, help="how many to run at once")
    ap.add_argument("--out", default="data/kmc_fast.csv")
    a = ap.parse_args()

    lib = compile_c()
    print("Loading MD runs")
    systems = {name: build(name, Path(a.root)) for name in a.systems}
    todo = [(rate, T, eb, n, seed) for rate in sorted(a.rates, reverse=True) for seed in a.seeds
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
        jobs = {pool.submit(run, lib, systems[n], rate, T, eb, seed, a): (n, rate, T, eb, seed) for rate, T, eb, n, seed in todo}
        for k, job in enumerate(as_completed(jobs), 1):
            key, (curve, tot, early) = jobs[job], job.result()
            if len(curve) == 0:                      # stopped before the first save point
                curve = np.array([[0.0, float("nan")]])
            half = curve[curve[:, 0] >= 0.75 * curve[-1, 0], 1]  # average the last quarter to smooth out the noise
            done[key] = half.mean()
            table.writerow([*key, int(not early), f"{curve[-1, 0]:.5f}", f"{done[key]:.2f}", *tot])
            curves.writerows([*key, f"{x:.6f}", f"{y:.2f}"] for x, y in curve)
            final.flush(); build_up.flush()          # make sure it's on disk
            print(f"[{k}/{len(todo)}, {(time.time() - start) / 60:.0f} min] {key[0]:<9}{key[1]:g} dpa/s {key[2]:>5.0f} K  sticking {key[3]}  seed {key[4]}: "
                  f"{done[key]:.1f} vacancies per million{f'  (stopped early at {curve[-1, 0]:.4f} dpa)' if early else ''}", flush=True)
    for rate in a.rates:                             # summary tables
        for eb in a.eb:
            print(f"\nVacancies per million atoms, {rate:g} dpa/s, sticking {eb} eV\n{'Temp':>7}" + "".join(f"{n:>12}" for n in a.systems))
            for T in a.temps:
                print(f"{T:>5.0f} K" + "".join(f"{np.mean([done[n, rate, T, eb, s] for s in a.seeds]):>12.1f}" for n in a.systems))
    print(f"\nSaved {a.out} in {(time.time() - start) / 60:.1f} minutes")


if __name__ == "__main__":
    main()
