#!/usr/bin/env python3
"""
KMC v2: damage build-up under continuous irradiation.

kmc.py follows ONE cascade. In a reactor or an ion-beam experiment, cascades keep
arriving. This script keeps adding cascades at a fixed dose rate and follows how
many vacancies build up in bulk W vs a nanoporous W network.

Each new cascade
  - is a defect set taken from one of the MD runs of that geometry, moved to a
    random equivalent position (a symmetry operation that maps the metal onto
    itself: any lattice translation in bulk; cubic rotations/reflections and
    half-box shifts in the strut network),
  - its interstitials glide in 1D (as in kmc.py) and can now also recombine with
    vacancies left by EARLIER cascades,
  - its vacancies join the population.
Between cascades, vacancies hop (E_m = 1.7 eV). Rejection KMC is used, which is
exact and O(1) per step: pick a vacancy and one of its 8 hops at the maximum
rate, accept with probability rate/max.

Sinks
  - Free surfaces (network, and any geometry from MD) absorb vacancies.
  - Bulk W grains have boundaries ~1 um away, far bigger than the MD box. They
    are added as a mean-field sink: each vacancy is removed at rate D * k^2,
    with sink strength k^2 = 60 / d^2 for grain diameter d (sphere of radius d/2).
    Set --grain 0 to switch it off. The network gets the same grain sink.
  - Optional vacancy-vacancy binding --eb (eV per first-neighbor bond broken).

Defaults mimic an ion-beam experiment (1e-3 dpa/s, 10 keV W cascades), which is
fast enough to simulate; a reactor is ~1e-7 dpa/s.

Usage
  python scripts/kmc_accumulate.py                         # defaults below
  python scripts/kmc_accumulate.py --temps 700 --dose 0.01
"""
import argparse
import csv
import itertools
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from kmc import KB, NU, EM_V, NN, SHELL2, load_md, run_sias  # noqa: E402

A0 = 3.165
NRT_10KEV = 0.8 * 10000 / (2 * 90)          # 44.4 displacements per 10 keV cascade

SYSTEMS = {
    "bulk": ["06_bulk10keV/seed%d" % s for s in range(1, 7)],
    "network": ["05_lattice/10keV_A_seed1", "05_lattice/10keV_A_seed2",
                "05_lattice/10keV_B_seed1", "05_lattice/10keV_B_seed2"],
}


# ------------------------------------------------------------- symmetry
def point_ops():
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            yield np.array(perm), np.array(signs)


def apply(op, x, M):
    perm, signs, shift = op
    return (x[..., perm] * signs + shift) % M


def metal_equal(metal, op, M):
    """True if op maps every metal site onto a metal site."""
    idx = np.argwhere(metal)
    y = apply(op, idx, M)
    return metal[y[:, 0], y[:, 1], y[:, 2]].all()


def build_library(root, runs):
    """Load MD runs of one geometry onto a common grid; return grid + defect sets."""
    base, lib = None, []
    for rel in runs:
        run = root / rel
        if not (run / "final.dump").exists() or not (run / "ref.dump").exists():
            print(f"  skip {rel} (missing)")
            continue
        s = load_md(run)
        if base is None:
            base = s
            align = (np.arange(3), np.ones(3, int), np.zeros(3, int))
        else:
            if s["M"] != base["M"]:
                print(f"  skip {rel} (different box)")
                continue
            M = s["M"]
            align = None
            for perm, signs in point_ops():
                for sh in itertools.product((0, M // 2), repeat=3):
                    op = (perm, signs, np.array(sh))
                    idx = np.argwhere(s["metal"])
                    y = apply(op, idx, M)
                    if base["metal"][y[:, 0], y[:, 1], y[:, 2]].all():
                        align = op
                        break
                if align:
                    break
            if align is None:
                print(f"  skip {rel} (could not align to {runs[0]})")
                continue
        M = base["M"]
        vac = apply(align, s["vac"], M)
        vac = vac[~base["surface"][vac[:, 0], vac[:, 1], vac[:, 2]]]
        sia = apply(align, s["sia"], M)
        lib.append((rel, vac, sia))
        print(f"  {rel}: {len(vac)} vacancies, {len(sia)} interstitials")
    return base, lib


def symmetry_ops(base):
    """Ops that map the metal onto itself (bulk: handled separately)."""
    M = base["M"]
    ops = []
    for perm, signs in point_ops():
        for sh in itertools.product((0, M // 2), repeat=3):
            op = (perm, signs, np.array(sh))
            if metal_equal(base["metal"], op, M):
                ops.append(op)
    return ops


# ------------------------------------------------------------- simulation
def simulate(base, lib, T, dose_rate, dose_max, grain_nm, eb, seed, n_samples=60,
             max_steps=300_000_000):
    rng = np.random.default_rng(seed)
    M, metal, surface = base["M"], base["metal"], base["surface"]
    n_sites = int(metal.sum())
    is_bulk = n_sites == M ** 3 // 2
    ops = None if is_bulk else symmetry_ops(base)

    kT = KB * T
    r_hop = NU * math.exp(-EM_V / kT)                   # per direction
    D = (A0 ** 2) * r_hop                               # A^2/s
    k_gb = 0.0 if grain_nm <= 0 else D * 60.0 / (grain_nm * 10.0) ** 2
    dt_cascade = NRT_10KEV / (n_sites * dose_rate)      # s between cascades
    n_cascades = int(round(dose_max / dose_rate / dt_cascade))

    vacgrid = np.zeros((M, M, M), np.int16)
    V = []                                              # list of [i, j, k]
    pos = {}                                            # site tuple -> index in V
    tot = dict(cascades=0, vac_in=0, recombined=0, sia_surface=0, sia_escaped=0,
               vac_surface=0, vac_gb=0, hops=0, steps=0)
    samples = []
    sample_every = max(1, n_cascades // n_samples)

    def add_vac(v):
        t = tuple(int(c) for c in v)
        if surface[t] or vacgrid[t]:
            return False
        vacgrid[t] = 1
        pos[t] = len(V)
        V.append(list(t))
        return True

    def remove_vac(n):
        t = tuple(V[n])
        vacgrid[t] = 0
        del pos[t]
        last = V.pop()
        if n < len(V):
            V[n] = last
            pos[tuple(last)] = n

    def vac_neighbors(t):
        return sum(vacgrid[(t[0] + d[0]) % M, (t[1] + d[1]) % M, (t[2] + d[2]) % M] > 0
                   for d in NN)

    steps_left = max_steps
    for c in range(n_cascades):
        # 1) new cascade at a random equivalent position
        _, vac, sia = lib[rng.integers(len(lib))]
        if is_bulk:
            sh = rng.integers(0, M // 2, 3) * 2 + rng.integers(0, 2)
            op = (np.arange(3), np.ones(3, int), sh)
        else:
            op = ops[rng.integers(len(ops))]
        for v in apply(op, vac, M):
            tot["vac_in"] += add_vac(v)
        s = dict(base, sia=apply(op, sia, M))
        before = int(vacgrid.sum())
        out, _ = run_sias(s, vacgrid, T, rng)
        # run_sias removed recombined vacancies from vacgrid; sync the list
        if out["recombined"]:
            for n in range(len(V) - 1, -1, -1):
                if vacgrid[tuple(V[n])] == 0:
                    t = tuple(V[n]); vacgrid[t] = 1; remove_vac(n)
        assert int(vacgrid.sum()) == before - out["recombined"] == len(V)
        tot["recombined"] += out["recombined"]
        tot["sia_surface"] += out["sia_surface"]
        tot["sia_escaped"] += out["sia_escaped"] + out["sia_lost"]
        tot["cascades"] += 1

        # 2) vacancies hop until the next cascade (rejection KMC)
        t, t_end = 0.0, dt_cascade
        while V and steps_left > 0:
            n = len(V)
            R = n * (8 * r_hop + k_gb)
            t += -math.log(1.0 - rng.random()) / R
            if t > t_end:
                break
            steps_left -= 1
            tot["steps"] += 1
            i = rng.integers(n)
            if rng.random() * (8 * r_hop + k_gb) < k_gb:
                remove_vac(i)
                tot["vac_gb"] += 1
                continue
            cur = tuple(V[i])
            d = NN[rng.integers(8)]
            new = ((cur[0] + d[0]) % M, (cur[1] + d[1]) % M, (cur[2] + d[2]) % M)
            if not metal[new] or vacgrid[new]:
                continue                                  # blocked hop
            if eb > 0:
                lost = vac_neighbors(cur) - (vac_neighbors(new) - 1)
                if lost > 0 and rng.random() > math.exp(-eb * lost / kT):
                    continue
            tot["hops"] += 1
            if surface[new]:
                remove_vac(i)
                tot["vac_surface"] += 1
                continue
            vacgrid[cur] = 0
            vacgrid[new] = 1
            del pos[cur]
            pos[new] = i
            V[i] = list(new)
        if steps_left <= 0:
            print("    step limit reached; stopping this run early")
            break

        if c % sample_every == 0 or c == n_cascades - 1:
            dose = (c + 1) * dt_cascade * dose_rate
            samples.append((dose, len(V), len(V) / n_sites * 1e6))

    clustered = 0
    for v in V:
        near = (np.array(v) + SHELL2) % M
        clustered += int((vacgrid[near[:, 0], near[:, 1], near[:, 2]] > 0).any())
    tot.update(vac_left=len(V), clustered=clustered, n_sites=n_sites,
               dose=samples[-1][0] if samples else 0.0,
               appm=len(V) / n_sites * 1e6)
    return tot, samples


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default="lammps")
    ap.add_argument("--systems", nargs="*", default=list(SYSTEMS))
    ap.add_argument("--temps", nargs="*", type=float, default=[600, 700, 800])
    ap.add_argument("--rate", type=float, default=1e-3, help="dpa/s")
    ap.add_argument("--dose", type=float, default=0.03, help="dpa")
    ap.add_argument("--grain", type=float, default=1000.0,
                    help="grain size in nm for the grain-boundary sink (0 = off)")
    ap.add_argument("--eb", nargs="*", type=float, default=[0.0],
                    help="vacancy binding energies to try, eV")
    ap.add_argument("--seeds", nargs="*", type=int, default=[1, 2])
    ap.add_argument("--out", default=".")
    ap.add_argument("--tag", default="", help="suffix for the output file names")
    ap.add_argument("--max-steps", type=float, default=3e8,
                    help="KMC step limit per run (a run stops early if it hits it)")
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args()

    root, out = Path(args.root), Path(args.out)
    rows, curves = [], []
    for name in args.systems:
        print(f"\n== {name}")
        base, lib = build_library(root, SYSTEMS[name])
        if not lib:
            continue
        for eb in args.eb:
            for T in args.temps:
                for seed in args.seeds:
                    t0 = time.time()
                    tot, samples = simulate(base, lib, T, args.rate, args.dose,
                                            args.grain, eb, seed,
                                            max_steps=int(args.max_steps))
                    print(f"  T={T:4.0f} K  eb={eb:.2f}  seed={seed}  "
                          f"cascades={tot['cascades']:4d}  vacancies left="
                          f"{tot['vac_left']:5d} ({tot['appm']:7.1f} appm)  "
                          f"surface={tot['vac_surface']:6d}  gb={tot['vac_gb']:6d}  "
                          f"recomb={tot['recombined']:5d}  [{time.time()-t0:.0f} s]",
                          flush=True)
                    rows.append(dict(system=name, T=T, eb=eb, seed=seed,
                                     rate=args.rate, grain_nm=args.grain, **tot))
                    curves.append((name, T, eb, seed, samples))

    if not rows:
        return
    (out / "data").mkdir(exist_ok=True)
    with open(out / "data" / f"kmc_accumulate{args.tag}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {out / 'data' / f'kmc_accumulate{args.tag}.csv'}")
    with open(out / "data" / f"kmc_accumulate{args.tag}_curves.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "T", "eb", "seed", "dose", "vacancies", "appm"])
        for name, T, eb, seed, samp in curves:
            for d, n, appm in samp:
                w.writerow([name, T, eb, seed, f"{d:.5f}", n, f"{appm:.1f}"])
    if args.no_plot:
        return
    plot(curves, args, out / "figures" / f"kmc_accumulate{args.tag}.png")


def plot(curves, args, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    COLORS = {"bulk": "#257de0", "network": "#f47230"}
    INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
    ebs = sorted({c[2] for c in curves})
    temps = sorted({c[1] for c in curves})
    fig, axes = plt.subplots(len(ebs), len(temps), squeeze=False,
                             figsize=(4.2 * len(temps), 3.6 * len(ebs)), sharey="row")
    for r, eb in enumerate(ebs):
        for c, T in enumerate(temps):
            ax = axes[r][c]
            shown = set()
            for name, TT, e, seed, s in curves:
                if TT != T or e != eb or not s:
                    continue
                d = [x[0] for x in s]
                y = [x[2] for x in s]
                ax.plot(d, y, color=COLORS.get(name, INK), lw=2, alpha=0.85,
                        label=None if name in shown else
                        ("bulk W (1 µm grains)" if name == "bulk" else
                         "nanoporous W, 10 nm ligaments"))
                shown.add(name)
            ax.set_title(f"{T:.0f} K" + (f", E_b = {eb} eV" if len(ebs) > 1 else ""),
                         fontsize=10, color=INK)
            ax.set_xlabel("dose (dpa)")
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            ax.grid(axis="y", color=GRID)
            ax.set_axisbelow(True)
        axes[r][0].set_ylabel("vacancies in the metal (appm)")
    axes[0][-1].legend(frameon=False, fontsize=8)
    fig.suptitle(f"Vacancy build-up under irradiation ({args.rate:g} dpa/s, "
                 f"10 keV cascades from MD)", color=INK)
    fig.tight_layout()
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=150, facecolor="white")
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()
