#!/usr/bin/env python3
"""
plot_real_kmc.py: does the long simulation change when the hits are 40 keV instead of 10 keV?

Reads data/kmc_real_hits.csv (40 keV), data/kmc_straight_10keV.csv (10 keV, same strand) and data/kmc_mason.csv (10 keV, solid).
Usage: python scripts/plot_real_kmc.py
"""
import csv                                                       # reads tables
from collections import defaultdict                              # groups the runs
import matplotlib                                                # plotting library
matplotlib.use("Agg")                                            # save to a file instead of opening a window
import matplotlib.pyplot as plt                                  # plotting commands
import numpy as np                                               # number tools

TEMPS = [600, 700, 750, 800, 850, 900, 950, 1000]                # temperatures in kelvin
FLOOR = 0.3                                                      # where to draw a result of zero, since a log plot can't show 0


def load(path, systems):
    """Average gaps per million atoms for every system, sticking and temperature (0.1 dpa, ion beam speed)."""
    found = defaultdict(list)                                    # repeats of the same run go in one list
    for r in csv.DictReader(open(path)):                         # one row per run
        if r["system"] in systems and float(r["rate"]) == 1e-3 and float(r["dose"]) > 0.09 and float(r["T"]) in TEMPS:
            found[r["system"], float(r["eb"]), int(float(r["T"]))].append(float(r["appm"]))  # save it
    return {k: np.mean(v) for k, v in found.items()}             # average the repeats


def switch(solid, strand):
    """Temperature where strands start holding less than solid (straight line between points on a log scale)."""
    gap = [np.log(max(strand[T], FLOOR) / solid[T]) for T in TEMPS]  # above zero = strands are worse
    for a, b, x, y in zip(TEMPS, TEMPS[1:], gap, gap[1:]):       # look at neighbors
        if x > 0 >= y:                                           # the sign flips between these two
            return a + (b - a) * x / (x - y)
    return float("nan")                                          # never flipped


small, strand10, big = load("data/kmc_mason.csv", ["solid"]), load("data/kmc_straight_10keV.csv", ["straight20"]), load("data/kmc_real_hits.csv", ["solid", "straight20"])
BLUE, GREEN = "#257de0", "#008f72"                              # solid tungsten, strands (same colors as the other plots)
fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True)   # two plots side by side
print(f"{'':<26}{'40 keV, strands vs solid at 600 K':>36}{'switch 10 keV':>16}{'switch 40 keV':>16}")
for ax, eb, title in zip(axes, (0.0, 0.3), ("If gaps move alone", "If gaps stick together")):
    line = {("solid", 10): {T: small["solid", eb, T] for T in TEMPS}, ("strand", 10): {T: strand10["straight20", eb, T] for T in TEMPS},
            ("solid", 40): {T: big["solid", eb, T] for T in TEMPS}, ("strand", 40): {T: big["straight20", eb, T] for T in TEMPS}}  # the four curves
    for (kind, keV), v in line.items():                          # draw them
        color = BLUE if kind == "solid" else GREEN
        ax.plot(TEMPS, [max(v[T], FLOOR) for T in TEMPS], color=color, lw=2.2 if keV == 40 else 1.5, ls="-" if keV == 40 else (0, (4, 2)),
                marker="o" if kind == "solid" else "^", ms=6.5, mfc=color if keV == 40 else "white", label=f"{'Solid' if kind == 'solid' else '20 nm strand'}, {keV} keV hits")
    s10, s40 = switch(line["solid", 10], line["strand", 10]), switch(line["solid", 40], line["strand", 40])  # where the lines cross
    r10, r40 = (line["strand", k][600] / line["solid", k][600] for k in (10, 40))  # how much worse strands are when cold
    print(f"{title:<26}{r40:>28.1f}x (10 keV: {r10:.1f}x){s10:>10.0f} K{s40:>14.0f} K")
    ax.set_yscale("log"); ax.set_ylim(FLOOR * 0.6, 4e4)          # each step up is 10 times more
    ax.set_yticks([FLOOR, 1, 10, 100, 1000, 10000], ["0", "1", "10", "100", "1,000", "10,000"]); ax.minorticks_off()
    ax.set_xticks([600, 700, 800, 900, 1000]); ax.set_xlabel("Temperature (K)"); ax.set_title(title, loc="left", fontsize=11)
    ax.spines[["top", "right"]].set_visible(False)               # cleaner frame
    ax.grid(axis="y", color="#e6e6e6", lw=0.8); ax.set_axisbelow(True)  # light guide lines
axes[0].set_ylabel("Atoms missing per million, at 0.1 dpa")
axes[0].legend(frameon=False, loc="lower left", fontsize=9)
fig.tight_layout()
fig.savefig("figures/kmc_real_hits.png", dpi=200, facecolor="white")
print("saved figures/kmc_real_hits.png")
