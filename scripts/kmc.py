#!/usr/bin/env python3
"""
Kinetic Monte Carlo (KMC): what happens to cascade defects after MD ends?

MD follows a cascade for ~20 ps. Defects keep moving long after that, but MD
cannot reach those timescales. KMC skips the vibrations and only simulates hops:

  1. list every possible hop and give it a rate  r = nu * exp(-E / kT)
  2. pick one hop at random, weighted by rate, and do it
  3. advance the clock by  dt = -ln(u) / R_total   (u random in (0, 1])

Starting point: the vacancies and interstitials left at the end of each MD run
(Wigner-Seitz analysis of ref.dump vs final.dump). The metal geometry (bulk,
pore, strut lattice) is taken from the same reference file, so free surfaces are
exactly where they were in MD.

Physics in this first version
  - Interstitials (SIAs) in W glide in 1D along a <111> direction with a tiny
    barrier and only occasionally rotate to another <111> direction. They are
    ~10^20 times faster than vacancies, so they are run first, with vacancies
    frozen (stage 1, nanoseconds).
  - An SIA disappears if it (a) comes within 2 neighbor shells of a vacancy
    (recombination), (b) reaches a free surface, or (c) travels more than
    R_ESCAPE from where it started (stands in for distant sinks such as grain
    boundaries and dislocations, which a small MD box does not contain).
  - Vacancies then hop between first-neighbor sites with E_m = 1.7 eV
    (stage 2, up to t_max). A vacancy that reaches a surface site is absorbed.
  - Optional vacancy-vacancy binding E_b (default 0): each first-neighbor
    vacancy bond broken by a hop adds E_b to its barrier.

Lattice: bcc sites in half-lattice-constant units, so every site has integer
coordinates and the 8 first neighbors are at (+-1, +-1, +-1).

Usage
  python scripts/kmc.py                      # all default runs, 300-1000 K, KMC seeds 1-3
  python scripts/kmc.py --temps 1000 --tmax 0.1
  python scripts/kmc.py --runs 05_lattice/10keV_A_seed1 --eb 0.2
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np

KB = 8.617e-5      # eV/K
NU = 1e13          # attempt frequency, 1/s
EM_V = 1.7         # vacancy migration energy in W, eV
EM_I = 0.05        # SIA 1D glide barrier, eV (DFT gives a few hundredths)
E_ROT = 0.38       # SIA rotation to another <111> direction, eV (approximate)
R_ESCAPE = 150.0   # Angstrom; SIA farther than this from its start = escaped

NN = np.array([(i, j, k) for i in (-1, 1) for j in (-1, 1) for k in (-1, 1)])
SHELL2 = np.vstack([NN, [(2, 0, 0), (-2, 0, 0), (0, 2, 0),
                         (0, -2, 0), (0, 0, 2), (0, 0, -2)]])
DIRS111 = np.array([(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)])

DEFAULT_RUNS = [
    ("bulk, 2 keV", "02_cascade"), ("bulk, 2 keV", "02_cascade/seed2"),
    ("bulk, 2 keV", "02_cascade/seed3"), ("bulk, 2 keV", "02_cascade/seed4"),
    ("bulk, 2 keV", "02_cascade/seed5"),
    ("pore, 2 keV", "04_pores/seed1"), ("pore, 2 keV", "04_pores/seed2"),
    ("pore, 2 keV", "04_pores/seed3"),
    ("bulk, 10 keV", "06_bulk10keV/seed1"), ("bulk, 10 keV", "06_bulk10keV/seed2"),
    ("bulk, 10 keV", "06_bulk10keV/seed3"), ("bulk, 10 keV", "06_bulk10keV/seed4"),
    ("bulk, 10 keV", "06_bulk10keV/seed5"), ("bulk, 10 keV", "06_bulk10keV/seed6"),
    ("10 nm strut, 10 keV", "05_lattice/10keV_A_seed1"),
    ("10 nm strut, 10 keV", "05_lattice/10keV_A_seed2"),
    ("node, 10 keV", "05_lattice/10keV_B_seed1"),
    ("node, 10 keV", "05_lattice/10keV_B_seed2"),
    ("sponge, 10 keV", "08_sponge/L40_lam16_seed1"),
]


# ---------------------------------------------------------------- MD input
def load_md(run):
    """Wigner-Seitz on one MD run -> lattice grid, surface sites, defects."""
    from ovito.io import import_file
    from ovito.modifiers import WignerSeitzAnalysisModifier
    from ovito.pipeline import FileSource

    pipe = import_file(str(run / "final.dump"))
    ws = WignerSeitzAnalysisModifier()
    ws.reference = FileSource()
    ws.reference.load(str(run / "ref.dump"))
    pipe.modifiers.append(ws)
    data = pipe.compute()
    pos = np.asarray(data.particles.positions)       # reference sites
    occ = np.asarray(data.particles["Occupancy"])
    L = data.cell[0, 0]
    origin = data.cell[:, 3]

    # map every site to integer half-lattice coordinates
    M = int(round(L / (3.165 / 2)))                # grid points per box edge
    h = L / M
    frac = (pos - origin) / h
    ang = 2 * np.pi * frac
    offset = np.angle(np.exp(1j * ang).mean(axis=0)) / (2 * np.pi)
    ijk = np.rint(frac - offset).astype(int) % M
    if M % 2:
        raise ValueError(f"{run}: odd grid size {M}, box is not whole bcc cells")
    par = (ijk[:, 0] + ijk[:, 1]) % 2, (ijk[:, 1] + ijk[:, 2]) % 2
    if par[0].any() and not par[0].all() or par[1].any() and not par[1].all():
        raise ValueError(f"{run}: sites do not map onto one bcc grid")

    metal = np.zeros((M, M, M), bool)
    metal[ijk[:, 0], ijk[:, 1], ijk[:, 2]] = True
    if metal.sum() != len(ijk):
        raise ValueError(f"{run}: two sites mapped to one grid point")
    coord = np.zeros((M, M, M), np.int8)
    for d in NN:
        coord += np.roll(metal, shift=-d, axis=(0, 1, 2))
    surface = metal & (coord < 8)

    vac = ijk[occ == 0]
    sia = np.repeat(ijk[occ >= 2], occ[occ >= 2] - 1, axis=0)
    # runs with several cascades in one box (points.txt) are reported per cascade
    n_casc = 1
    if (run / "points.txt").exists():
        n_casc = sum(1 for l in open(run / "points.txt") if l.strip() and not l.startswith("#"))
    return dict(M=M, h=h, metal=metal, surface=surface, vac=vac, sia=sia,
                n_cascades=n_casc)


# ---------------------------------------------------------------- stage 1
def run_sias(sys_, vacgrid, T, rng):
    """1D-gliding SIAs with frozen vacancies. Returns counts and elapsed time."""
    M, h, metal, surface = sys_["M"], sys_["h"], sys_["metal"], sys_["surface"]
    r_glide = 2 * NU * math.exp(-EM_I / (KB * T))     # forward or back
    r_rot = 3 * NU * math.exp(-E_ROT / (KB * T))      # to one of 3 others
    R = r_glide + r_rot
    p_rot = r_rot / R
    esc2 = (R_ESCAPE / h) ** 2
    out = dict(recombined=0, sia_surface=0, sia_escaped=0, sia_lost=0)
    t_stage = 0.0

    for start in rng.permutation(sys_["sia"]):
        p = start.copy()                               # unwrapped position
        d = DIRS111[rng.integers(4)]
        t = 0.0
        for _ in range(2_000_000):
            w = p % M
            if surface[tuple(w)]:
                out["sia_surface"] += 1
                break
            near = (w + SHELL2) % M
            hit = np.nonzero(vacgrid[near[:, 0], near[:, 1], near[:, 2]])[0]
            if hit.size:
                v = near[hit[0]]
                vacgrid[tuple(v)] -= 1
                out["recombined"] += 1
                break
            if ((p - start) ** 2).sum() > esc2:
                out["sia_escaped"] += 1
                break
            t += -math.log(1.0 - rng.random()) / R
            if rng.random() < p_rot:
                d = DIRS111[rng.integers(4)]
            else:
                step = d if rng.random() < 0.5 else -d
                if not metal[tuple((p + step) % M)]:   # glided out of the metal
                    out["sia_surface"] += 1
                    break
                p += step
        else:
            out["sia_lost"] += 1
        t_stage = max(t_stage, t)
    return out, t_stage


# ---------------------------------------------------------------- stage 2
def run_vacancies(sys_, vacgrid, T, tmax, eb, rng, t0=0.0):
    """Residence-time (BKL) KMC of vacancies. Returns counts and history."""
    M, metal, surface = sys_["M"], sys_["metal"], sys_["surface"]
    V = np.argwhere(vacgrid > 0)
    V = np.repeat(V, vacgrid[V[:, 0], V[:, 1], V[:, 2]], axis=0)
    kT = KB * T
    t = t0
    hist = [(t, len(V))]
    absorbed = 0
    hops = 0
    while len(V):
        tgt = (V[:, None, :] + NN[None, :, :]) % M                # (n, 8, 3)
        ti, tj, tk = tgt[..., 0], tgt[..., 1], tgt[..., 2]
        ok = metal[ti, tj, tk] & (vacgrid[ti, tj, tk] == 0)
        E = np.full(ok.shape, EM_V)
        if eb > 0:
            nb = lambda q: sum(vacgrid[(q[..., 0] + dx) % M, (q[..., 1] + dy) % M,
                                       (q[..., 2] + dz) % M] > 0 for dx, dy, dz in NN)
            before = nb(V)[:, None]
            after = nb(tgt) - 1                  # the vacancy's own old site
            E = E + eb * np.maximum(0, before - after)
        rates = np.where(ok, NU * np.exp(-E / kT), 0.0).ravel()
        Rtot = rates.sum()
        if Rtot == 0:
            break
        t += -math.log(1.0 - rng.random()) / Rtot
        if t > tmax:
            break
        e = np.searchsorted(np.cumsum(rates), rng.random() * Rtot)
        n, k = divmod(int(e), 8)
        old, new = V[n], tgt[n, k]
        vacgrid[tuple(old)] -= 1
        hops += 1
        if surface[tuple(new)]:
            V = np.delete(V, n, axis=0)
            absorbed += 1
            hist.append((t, len(V)))
        else:
            vacgrid[tuple(new)] += 1
            V[n] = new
    hist.append((min(t, tmax), len(V)))

    clustered = 0
    for v in V:
        near = (v + SHELL2) % M
        clustered += int((vacgrid[near[:, 0], near[:, 1], near[:, 2]] > 0).any())
    return dict(vac_absorbed=absorbed, vac_left=len(V), clustered=clustered,
                hops=hops), hist


# ---------------------------------------------------------------- driver
def simulate(sys_, T, tmax, eb, seed):
    rng = np.random.default_rng(seed)
    M, surface = sys_["M"], sys_["surface"]
    vacgrid = np.zeros((M, M, M), np.int16)
    v_core = [v for v in sys_["vac"] if not surface[tuple(v)]]
    for v in v_core:
        vacgrid[tuple(v)] += 1
    res = dict(vac_start=len(v_core), sia_start=len(sys_["sia"]),
               n_cascades=sys_.get("n_cascades", 1))
    s1, t1 = run_sias(sys_, vacgrid, T, rng)
    res.update(s1)
    res["vac_after_sias"] = int(vacgrid.sum())
    s2, hist = run_vacancies(sys_, vacgrid, T, tmax, eb, rng, t0=t1)
    res.update(s2)
    res["t_sia_stage"] = t1
    return res, hist


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default="lammps", help="folder with the MD runs")
    ap.add_argument("--runs", nargs="*", help="run folders (relative to --root)")
    ap.add_argument("--temps", nargs="*", type=float, default=[300, 600, 700, 800, 900, 1000])
    ap.add_argument("--tmax", type=float, default=1.0, help="seconds")
    ap.add_argument("--eb", type=float, default=0.0, help="vacancy binding, eV")
    ap.add_argument("--seeds", nargs="*", type=int, default=[1, 2, 3],
                    help="KMC random seeds (each MD run is repeated with each)")
    ap.add_argument("--out", default=".", help="repo folder for data/ and figures/")
    args = ap.parse_args()

    root = Path(args.root)
    runs = [(r, r) for r in args.runs] if args.runs else DEFAULT_RUNS
    rows, curves = [], []
    hdr = (f"{'run':28s} {'T':>5s} {'seed':>4s} {'V0':>4s} {'I0':>4s} {'recomb':>6s} "
           f"{'I_surf':>6s} {'I_esc':>5s} {'V_surf':>6s} {'V_left':>6s} {'clust':>5s}")
    print(hdr)
    print("-" * len(hdr))
    for label, rel in runs:
        run = root / rel
        if not (run / "final.dump").exists() or not (run / "ref.dump").exists():
            print(f"{rel:28s} skipped (missing ref.dump or final.dump)")
            continue
        sys_ = load_md(run)
        for T in args.temps:
            for seed in args.seeds:
                res, hist = simulate(sys_, T, args.tmax, args.eb, seed)
                print(f"{rel:28s} {T:5.0f} {seed:4d} {res['vac_start']:4d} "
                      f"{res['sia_start']:4d} {res['recombined']:6d} "
                      f"{res['sia_surface']:6d} {res['sia_escaped']:5d} "
                      f"{res['vac_absorbed']:6d} {res['vac_left']:6d} "
                      f"{res['clustered']:5d}")
                rows.append(dict(label=label, run=rel, T=T, kmc_seed=seed,
                                 tmax=args.tmax, eb=args.eb, **res))
                if seed == args.seeds[0]:
                    curves.append((label, rel, T, hist, res["vac_start"]))

    print("\nV0/I0 = vacancies/interstitials left by MD (vacancies on surface sites")
    print("not counted); recomb = SIA met a vacancy; I_surf/I_esc = SIA reached a")
    print(f"surface / escaped > {R_ESCAPE/10:.0f} nm; V_surf = vacancies absorbed at a")
    print(f"surface; V_left = vacancies after {args.tmax:g} s; clust = V_left with a")
    print("vacancy neighbor within 2 shells.")

    if not rows:
        return
    out = Path(args.out)
    (out / "data").mkdir(exist_ok=True)
    with open(out / "data" / "kmc_results.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {out / 'data' / 'kmc_results.csv'}")
    summarize(rows, args, out / "figures" / "kmc_summary.png")
    plot(curves, args, out / "figures" / "kmc_vacancies_vs_time.png")


# validated categorical palette (light mode), fixed order
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac",
          "#008a17", "#6a4ce2", "#ec4647"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def summarize(rows, args, path):
    """Per system: vacancies left by MD, and % still in the metal after tmax."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    labels = list(dict.fromkeys(r["label"] for r in rows))
    temps = sorted({r["T"] for r in rows})
    print(f"\nSummary over MD seeds x KMC seeds (vacancies after {args.tmax:g} s)")
    print(f"{'system':16s} {'V0':>10s} " + " ".join(f"{T:>12.0f}K" for T in temps))
    v0, frac = {}, {}
    for lab in labels:
        rr = [r for r in rows if r["label"] == lab]
        starts = {r["run"]: r["vac_start"] / r["n_cascades"] for r in rr}
        v0[lab] = (np.mean(list(starts.values())), np.std(list(starts.values())),
                   len(starts))
        line = f"{lab:16s} {v0[lab][0]:6.1f}+-{v0[lab][1]:<4.1f}"
        for T in temps:
            left = np.array([r["vac_left"] / r["n_cascades"] for r in rr if r["T"] == T])
            f = np.array([r["vac_left"] / r["vac_start"] * 100 if r["vac_start"]
                          else np.nan for r in rr if r["T"] == T])
            frac[lab, T] = (np.nanmean(f), np.nanstd(f))
            line += f" {left.mean():5.1f} ({frac[lab, T][0]:3.0f}%)"
        print(line)

    plt.rcParams.update({"font.size": 10, "text.color": INK,
                         "axes.labelcolor": INK})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2),
                                 gridspec_kw=dict(width_ratios=[1, 1.25]))
    col = {lab: COLORS[i] for i, lab in enumerate(labels)}

    x = np.arange(len(labels))
    m = [v0[l][0] for l in labels]
    e = [v0[l][1] for l in labels]
    a1.bar(x, m, width=0.62, color=[col[l] for l in labels], yerr=e,
           error_kw=dict(ecolor=INK2, lw=1, capsize=3))
    for xi, mi, l in zip(x, m, labels):
        a1.text(xi, mi + max(m) * 0.03 + v0[l][1], f"{mi:.0f}", ha="center",
                va="bottom", color=INK, fontsize=9)
    a1.set_xticks(x, [l.replace(", ", "\n") for l in labels])
    a1.set_ylabel("vacancies inside the metal")
    a1.set_title("Left by one MD cascade\n(stays this way at 300 K)",
                 fontsize=10, color=INK)
    style(a1)

    for lab in labels:
        y = [frac[lab, T][0] for T in temps]
        ye = [frac[lab, T][1] for T in temps]
        a2.errorbar(temps, y, yerr=ye, color=col[lab], lw=2, marker="o", ms=7,
                    mec="white", mew=1.5, capsize=3, label=lab)
    a2.set_xticks(temps, [f"{T:.0f}" for T in temps])
    a2.set_xlabel("temperature (K)")
    a2.set_xlim(temps[0] - 60, temps[-1] + 60)
    a2.set_ylim(-5, 110)
    a2.set_ylabel(f"% of vacancies still in the metal after {args.tmax:g} s")
    a2.set_title("Where they go when heated (KMC)", fontsize=10, color=INK)
    a2.legend(frameon=False, fontsize=9, loc="center left",
              bbox_to_anchor=(1.0, 0.5))
    style(a2)
    a2.grid(axis="x", visible=False)
    fig.text(0.01, 0.01, f"Mean +- std over MD seeds and {len(args.seeds)} KMC "
             f"seeds each. E_m = {EM_V} eV, E_b = {args.eb} eV.",
             color=INK2, fontsize=8)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=160, facecolor="white")
    print(f"Wrote {path}")


def plot(curves, args, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    temps = sorted({c[2] for c in curves})
    if len(temps) > 3:                      # keep the figure readable
        temps = [T for T in temps if T in (300, 800, 1000)] or temps[-3:]
    labels = list(dict.fromkeys(c[0] for c in curves))
    colors = dict(zip(labels, COLORS))
    fig, axes = plt.subplots(1, len(temps), figsize=(4.5 * len(temps), 4),
                             sharey=True, squeeze=False)
    t_lo = 1e-12
    for ax, T in zip(axes[0], temps):
        shown = set()
        for label, rel, TT, hist, v0 in curves:
            if TT != T:
                continue
            t = np.array([max(x[0], t_lo) for x in hist])
            n = np.array([x[1] for x in hist], float)
            t = np.concatenate([[t_lo], t, [args.tmax]])
            n = np.concatenate([[v0], n, [n[-1]]])
            ax.step(t, n, where="post", color=colors[label], alpha=0.8,
                    label=None if label in shown else label)
            shown.add(label)
        ax.set_xscale("log")
        ax.set_xlim(t_lo, args.tmax)
        ax.set_title(f"{T:.0f} K")
        ax.set_xlabel("time after cascade (s)")
    axes[0][0].set_ylabel("vacancies left in the metal")
    axes[0][-1].legend(fontsize=8, frameon=False)
    fig.suptitle(f"Vacancies left vs time after each MD cascade (KMC seed "
                 f"{args.seeds[0]}, E_m = {EM_V} eV)")
    fig.tight_layout()
    path.parent.mkdir(exist_ok=True)
    for ax in axes[0]:
        style(ax)
    fig.savefig(path, dpi=150, facecolor="white")
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()
