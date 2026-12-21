#!/usr/bin/env python3
"""
Crossover plot for the KMC build-up temperature scan (lammps/run_kmc_scan.sh).

Reads every data/kmc_accumulate_scan_*_curves.csv, takes the vacancy level at a
common dose (default 0.015 dpa, interpolated along each run's curve, averaged over
seeds), and plots it against temperature for bulk W and the nanoporous network,
with and without vacancy binding. Where the two lines cross is the temperature
above which nanoporous W ends up with fewer vacancies than bulk.

Usage:  python scripts/plot_crossover.py [--dose 0.015]
"""
import argparse
import csv
import glob
from collections import defaultdict

import numpy as np

COL = {"bulk": "#257de0", "network": "#f47230"}
NAME = {"bulk": "bulk W (1 µm grains)", "network": "nanoporous W, 10 nm ligaments"}
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dose", type=float, default=0.015)
    ap.add_argument("--out", default="figures/kmc_crossover.png")
    a = ap.parse_args()

    curves = defaultdict(list)                      # (sys, eb, T, seed) -> [(dose, appm)]
    for fn in sorted(glob.glob("data/kmc_accumulate_scan_*_curves.csv")):
        for r in csv.DictReader(open(fn)):
            key = (r["system"], float(r["eb"]), float(r["T"]), int(r["seed"]))
            curves[key].append((float(r["dose"]), float(r["appm"])))
    if not curves:
        print("no scan results found in data/")
        return

    vals = defaultdict(list)                        # (sys, eb, T) -> [appm at dose]
    short = []
    for (sysn, eb, T, seed), pts in curves.items():
        pts.sort()
        d = np.array([p[0] for p in pts]); y = np.array([p[1] for p in pts])
        if d[-1] < a.dose * 0.98:
            short.append((sysn, eb, T, seed, d[-1]))
            continue
        vals[sysn, eb, T].append(float(np.interp(a.dose, d, y)))

    ebs = sorted({k[1] for k in vals})
    rows = []
    print(f"Vacancies in the metal at {a.dose} dpa (appm, mean over seeds)")
    print(f"{'E_b':>5s} {'T':>6s} {'bulk':>10s} {'network':>10s} {'network/bulk':>13s}")
    for eb in ebs:
        temps = sorted({k[2] for k in vals if k[1] == eb})
        for T in temps:
            b, n = vals.get(("bulk", eb, T)), vals.get(("network", eb, T))
            bm = np.mean(b) if b else np.nan
            nm = np.mean(n) if n else np.nan
            rows.append((eb, T, bm, nm))
            print(f"{eb:5.2f} {T:6.0f} {bm:10.0f} {nm:10.0f} {nm / bm:13.2f}")
    for s in short:
        print(f"  (left out: {s[0]} E_b={s[1]} {s[2]:.0f} K seed {s[3]} only reached {s[4]:.4f} dpa)")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, len(ebs), figsize=(5.6 * len(ebs), 4.3),
                             sharey=True, squeeze=False)
    for ax, eb in zip(axes[0], ebs):
        rr = [r for r in rows if r[0] == eb]
        T = np.array([r[1] for r in rr])
        FLOOR = 1.0                                  # appm; 0 cannot sit on a log axis
        for sysn, i in (("bulk", 2), ("network", 3)):
            y = np.array([r[i] for r in rr])
            m = np.isfinite(y)
            yp = np.where(y < FLOOR, FLOOR, y)
            ax.plot(T[m], yp[m], color=COL[sysn], lw=2, marker="o", ms=7, mec="white",
                    mew=1.5, label=NAME[sysn])
            z = m & (y < FLOOR)
            if z.any():                              # all vacancies gone: arrow at the floor
                ax.plot(T[z], yp[z], ls="none", marker="v", ms=10, color=COL[sysn],
                        mec="white", mew=1.5)
        ax.set_ylim(FLOOR * 0.6, 3e4)
        ax.text(T.min(), FLOOR * 1.25, "\u25bc = no vacancies left (below 1 appm)",
                fontsize=8, color=INK2)
        # crossover: where log(network/bulk) changes sign
        ratio = np.log10(np.array([r[3] for r in rr]) / np.array([r[2] for r in rr]))
        for j in range(len(rr) - 1):
            if np.isfinite(ratio[j:j + 2]).all() and ratio[j] > 0 >= ratio[j + 1]:
                Tx = T[j] + (T[j + 1] - T[j]) * ratio[j] / (ratio[j] - ratio[j + 1])
                ax.axvline(Tx, color=INK2, ls="--", lw=1)
                ax.annotate(f"crossover ≈ {Tx:.0f} K", xy=(Tx, 1), xycoords=("data", "axes fraction"),
                            xytext=(6, -14), textcoords="offset points", color=INK, fontsize=9)
                print(f"E_b = {eb}: crossover at about {Tx:.0f} K")
                break
        ax.set_yscale("log")
        ax.set_xlabel("temperature (K)")
        ax.set_title("no vacancy binding" if eb == 0 else f"vacancy binding E_b = {eb} eV",
                     fontsize=10, color=INK)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.grid(axis="y", color=GRID, which="major")
        ax.set_axisbelow(True)
    axes[0][0].set_ylabel(f"vacancies in the metal at {a.dose} dpa (appm)")
    axes[0][-1].legend(frameon=False, fontsize=9)
    fig.suptitle("When does nanoporous W beat bulk W? (KMC, 10 keV cascades, "
                 "1e-3 dpa/s)", color=INK)
    fig.tight_layout()
    fig.savefig(a.out, dpi=160, facecolor="white")
    print(f"Wrote {a.out}")


if __name__ == "__main__":
    main()
