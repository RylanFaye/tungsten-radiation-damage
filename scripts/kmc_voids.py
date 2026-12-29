#!/usr/bin/env python3
"""
How many vacancies stay in hot tungsten at reactor speed? Rerun of kmc_fast.py with starter voids.

kmc_fast.py says hot solid tungsten ends up with zero vacancies. That is wrong. The box is only hit about once
every 2,000 seconds, and at 1000 K a loose vacancy is gone in about 6 seconds, so a void never gets started.
Real neutron-irradiated tungsten has voids. Here every box starts with tiny voids at the measured spacing, and
vacancies walk until they hit a void, a surface or a grain boundary.

One number is fitted: how many displaced atoms end up as loose vacancies. It is set so solid tungsten matches
the 900 C measurement (1173 K), then used unchanged for the other temperatures and for the strands.

Data
  neutrons: https://publikationen.bibliothek.kit.edu/1000151465/149582032
  W ions:   https://arxiv.org/abs/2604.12612

Usage: python scripts/kmc_voids.py        (needs a C compiler, like kmc_fast.py)
"""
import csv                                           # saves the table
import ctypes                                        # lets Python call the C code
import subprocess                                    # runs the compiler
import tempfile                                      # place for the compiled file
import time                                          # timing
from concurrent.futures import ThreadPoolExecutor    # runs several boxes at once
from pathlib import Path                             # file paths

import numpy as np                                   # number and array tools

NEUTRONS = {873: (0.922, 3.7e22, 0.61), 1173: (0.902, 6.7e22, 0.44), 1273: (0.925, 6.2e22, 0.77),
            1373: (0.922, 1.2e22, 0.91), 1473: (0.862, 8.5e22, 0.32)}  # kelvin -> dpa, voids per m3, % of metal that is void
IONS = [(0.1, 3.3e22, 0.12), (0.5, 2.1e22, 0.35), (2.3, 1.7e22, 0.46)]  # same, for W ions at 1350 K
M = 252                                              # grid points along the box
H = 0.3165 / 2                                       # grid step in nm (half the tungsten lattice), so the box is 40 nm wide
START = 0.5                                          # starter void radius in nm
GRAIN = 1000                                         # grain size in nm
EXTRA = 21.0 / 10.6                                  # MD (Mason model): vacancies left per cascade in a 10 nm strand vs solid
BOXES = 8                                            # boxes per case, each with voids in different places


def compile_c():
    """Turn kmc_voids.c into something Python can call."""
    lib = Path(tempfile.mkdtemp()) / "kmc_voids.so"
    subprocess.run(["cc", "-O3", "-shared", "-fPIC", "-o", str(lib), str(Path(__file__).with_name("kmc_voids.c")), "-lm"], check=True)
    return ctypes.CDLL(str(lib))


def shape(strand):
    """The metal: solid (None) or round strands crossing in 3D, same layout as the MD. 1 = deep inside, 2 = within 5 nm of a surface."""
    if strand is None:
        return np.ones((M, M, M), np.uint8)
    period = {10: M // 2, 20: M}[strand]             # strands repeat every 20 nm or 40 nm
    a = (np.arange(M) % period - period / 2) * H     # distance from the strand's center line
    x, y, z = np.meshgrid(a, a, a, indexing="ij", sparse=True)
    radius = period * H / 4                          # strand radius is a quarter of the repeat
    depth = radius - np.sqrt(np.minimum(np.minimum(x**2 + y**2, y**2 + z**2), x**2 + z**2))  # distance to the surface
    return np.where(depth <= 0, 0, np.where(depth < 5, 2, 1)).astype(np.uint8)


def one_box(lib, grid, dose, density, supply, boost, seed):
    """One box. Returns the vacancies held in voids per million atoms and the average void width in nm."""
    g = grid.copy()                                  # each box gets its own copy
    atoms = (g > 0).sum() / 4                        # one atom for every 4 grid points
    want = density * (g > 0).sum() * (H * 1e-9) ** 3  # voids that should be in this box
    rng = np.random.default_rng(seed)
    voids = int(want) + (rng.random() < want % 1)    # round up or down at random so the average is right
    more = 1 + (boost - 1) * (g == 2).sum() / (g > 0).sum()  # extra vacancies made near surfaces
    walkers = int(supply * dose * atoms * more)      # loose vacancies to release
    p_grain = (2 * H) ** 2 * 60 / (8 * GRAIN**2)     # chance per hop of reaching a grain boundary
    radius, fate = np.zeros(voids + 1), np.zeros(3, np.int64)
    ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    d, i, l = ctypes.c_double, ctypes.c_int, ctypes.c_int64
    lib.grow(ptr(g), i(M), d(H), i(voids), d(START), l(walkers), d(boost), d(p_grain), ctypes.c_uint64(seed), ptr(radius), ptr(fate))
    held = (4 / 3 * np.pi * radius[:voids] ** 3).sum() / (4 * H**3)  # empty space in the voids, counted in missing atoms
    return 1e6 * held / atoms, 2 * radius[:voids].mean() if voids else 0.0


def many(lib, pool, grid, dose, density, supply, boost=1.0, seed=1):
    """Average over several boxes. Returns vacancies per million, the uncertainty, and void width."""
    out = np.array(list(pool.map(lambda k: one_box(lib, grid, dose, density, supply, boost, 1000 * seed + k), range(BOXES))))
    return out[:, 0].mean(), out[:, 0].std(ddof=1) / BOXES**0.5, out[out[:, 1] > 0, 1].mean() if out[:, 1].any() else 0.0


def main():
    lib, start = compile_c(), time.time()
    grids = {None: shape(None), 10: shape(10), 20: shape(20)}
    rows = []
    with ThreadPoolExecutor(8) as pool:              # C lets go of Python while it runs, so these run in parallel
        dose, density, share = NEUTRONS[1173]        # the measurement we match
        supply = share / 100 / dose                  # first guess: every loose vacancy ends up in a void
        for _ in range(3):                           # adjust until solid tungsten matches
            supply *= 1e4 * share / many(lib, pool, grids[None], dose, density, supply)[0]
        print(f"Loose vacancies per displaced atom: {100 * supply:.2f}% (fitted at 1173 K)")
        print(f"\nReactor neutrons, vacancies held in voids per million atoms\n{'':>7}{'measured':>10}{'solid':>14}{'20 nm strands':>18}{'10 nm strands':>18}")
        for k, (T, (dose, density, share)) in enumerate(NEUTRONS.items(), 10):
            solid = many(lib, pool, grids[None], dose, density, supply, seed=k)
            low = {s: many(lib, pool, grids[s], dose, density, supply, 1.0, k) for s in (10, 20)}     # same supply as solid
            high = {s: many(lib, pool, grids[s], dose, density, supply, EXTRA, k) for s in (10, 20)}  # extra vacancies near surfaces
            rows.append(["neutrons", T, dose, density, 1e4 * share, *[round(v, 1) for v in (solid[0], solid[1], solid[2], low[20][0], high[20][0], low[10][0], high[10][0])]])
            print(f"{T:>5} K{1e4 * share:>10,.0f}{solid[0]:>9,.0f} +-{solid[1]:>3.0f}{f'{low[20][0]:.0f} to {high[20][0]:.0f}':>18}{f'{low[10][0]:.0f} to {high[10][0]:.0f}':>18}", flush=True)
        print(f"\nTest on W ions at 1350 K (not used in the fit)\n{'':>9}{'measured':>10}{'solid':>9}")
        for k, (dose, density, share) in enumerate(IONS, 20):
            solid = many(lib, pool, grids[None], dose, density, supply, seed=k)
            rows.append(["W ions", 1350, dose, density, 1e4 * share, *[round(v, 1) for v in solid], "", "", "", ""])
            print(f"{dose:>5} dpa{1e4 * share:>10,.0f}{solid[0]:>9,.0f}", flush=True)
    with open("data/kmc_voids.csv", "w", newline="") as f:
        csv.writer(f).writerows([["source", "T_K", "dose_dpa", "voids_per_m3", "measured_appm", "solid_appm", "solid_error", "solid_void_width_nm",
                                  "strand20_low", "strand20_high", "strand10_low", "strand10_high"]] + rows)
    print(f"\nSaved data/kmc_voids.csv in {(time.time() - start) / 60:.1f} minutes")


if __name__ == "__main__":
    main()
