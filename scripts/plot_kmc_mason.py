#!/usr/bin/env python3
"""
Gaps left in solid, nanoporous and nanocrystalline tungsten, using the new hits (Mason 2017 force model).
Left and middle: ion beam speed, from kmc_mason.py. Right: reactor speed, from kmc_voids.py, which starts with real voids.

Usage: python scripts/plot_kmc_mason.py
"""
import csv                                           # reads the tables
from collections import defaultdict                  # groups the runs

import matplotlib                                    # plotting library
matplotlib.use("Agg")                                # save to a file instead of opening a window
import matplotlib.pyplot as plt                      # plotting commands
import numpy as np                                   # number and array tools

SHOW = [("solid", "solid tungsten", "#257de0", "o", "-"), ("strand10", "10 nm strands", "#d9531e", "s", "-"),
        ("strand20", "20 nm strands", "#008f72", "^", "-"), ("grains20", "nanocrystalline, 20 nm grains", "#7a4fc0", "v", "--")]
FLOOR = 0.3                                          # zero is drawn here, since a log axis can't show it
RATE = 1e-3                                          # ion beam speed in dpa per second

runs = defaultdict(list)                             # (system, sticking, temperature) -> gap counts at 0.1 dpa
for r in csv.DictReader(open("data/kmc_mason.csv")):
    if float(r["rate"]) == RATE and r["finished"] == "1":
        runs[r["system"], float(r["eb"]), float(r["T"])].append(float(r["appm"]))
temps = sorted({k[2] for k in runs})                 # all the temperatures
reach = defaultdict(list)                            # solid tungsten if loose atoms travel 7.5 to 60 nm (the main runs use 15)
for r in csv.DictReader(open("data/kmc_mason_checks.csv")):
    if r["system"] == "solid" and r["check"].startswith("escape"):
        reach[float(r["eb"]), float(r["T"])].append(float(r["appm"]))
mean = lambda s, eb: np.array([np.mean(runs[s, eb, T]) for T in temps])  # average over repeats
voids = list(csv.DictReader(open("data/kmc_voids.csv")))  # reactor speed and W ion test
reactor = [r for r in voids if r["source"] == "neutrons"]
ion = next(r for r in voids if r["source"] == "W ions" and float(r["dose_dpa"]) == 0.1)


def crossover(eb, system):
    """Temperature where this one drops below solid (straight line between points on a log scale)."""
    gap = np.log(np.maximum(mean(system, eb), 0.1)) - np.log(np.maximum(mean("solid", eb), 0.1))
    for i in range(len(temps) - 1):
        if gap[i] > 0 >= gap[i + 1]:                 # it crosses between these two temperatures
            return temps[i] + (temps[i + 1] - temps[i]) * gap[i] / (gap[i] - gap[i + 1])
    return None if gap[0] > 0 else temps[0]


plt.rcParams.update({"font.size": 12, "axes.titlesize": 12.5, "axes.titlelocation": "left"})
fig, axes = plt.subplots(1, 3, figsize=(14.5, 5.9), sharey=True)
for ax, eb, stick in ((axes[0], 0.0, "gaps move alone"), (axes[1], 0.3, "gaps stick together")):
    for system, label, color, mark, dash in SHOW:
        ax.plot(temps, np.maximum(mean(system, eb), FLOOR), color=color, lw=2, ls=dash, marker=mark, ms=7, label=label)
    ax.fill_between(temps, [max(min(reach[eb, T]), FLOOR) for T in temps], [max(reach[eb, T]) for T in temps], color=SHOW[0][2], alpha=0.15, lw=0,
                    label="solid, if loose atoms travel 7.5 to 60 nm")  # shows how unsure the solid line is
    ax.plot(1350, float(ion["measured_appm"]), "D", ms=9, mfc="white", mec="#191919", mew=1.6, ls="none", label="measured, solid tungsten")
    ax.set_title(f"Ion beam speed, 0.1 dpa\n{stick}")
ax = axes[2]
T = [float(r["T_K"]) for r in reactor]               # temperatures with neutron data
num = lambda key: [float(r[key]) for r in reactor]   # one column of the table
ax.plot(T, num("solid_appm"), color=SHOW[0][2], lw=2, marker="o", ms=7)
for size, (_, _, color, mark, _) in ((10, SHOW[1]), (20, SHOW[2])):
    lo, hi = num(f"strand{size}_low"), num(f"strand{size}_high")
    ax.fill_between(T, lo, hi, color=color, alpha=0.3, lw=0)  # band from low to high guess
    ax.plot(T, hi, color=color, lw=1.5, marker=mark, ms=6)
ax.plot(T, num("measured_appm"), "D", ms=9, mfc="white", mec="#191919", mew=1.6, ls="none")
ax.set_title("Reactor speed, 0.9 dpa\nstarting with real voids")
for ax in axes:
    ax.set_yscale("log"); ax.set_ylim(FLOOR * 0.75, 4e4); ax.set_xlim(570, 1510)
    ax.set_yticks([FLOOR, 1, 10, 100, 1000, 10000], ["0", "1", "10", "100", "1,000", "10,000"]); ax.minorticks_off()
    ax.set_xlabel("Temperature (K)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e1e0d9", lw=0.8); ax.set_axisbelow(True)
axes[0].set_ylabel("Gaps per million atoms")
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, frameon=False, loc="lower center", ncol=3)
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig("figures/kmc_mason.png", dpi=150, facecolor="white")
print("Saved figures/kmc_mason.png\n\nIon beam speed, 0.1 dpa: temperature where each one starts beating solid tungsten")
for eb, stick in ((0.0, "gaps move alone"), (0.3, "gaps stick together")):
    print(f"  {stick:<20}" + ", ".join(f"{label} {'never' if (t := crossover(eb, s)) is None else f'{t:.0f} K'}" for s, label, *_ in SHOW[1:]))
