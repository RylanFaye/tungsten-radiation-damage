#!/usr/bin/env python3
"""
Plots the kmc_fast.py scan: vacancies left in bulk, 10 nm and 20 nm strands at each damage rate.
Usage: python scripts/plot_kmc_fast.py
"""
import csv                                           # reads the table
from collections import defaultdict                  # groups the runs

import matplotlib                                    # plotting library
matplotlib.use("Agg")                                # save to a file instead of opening a window
import matplotlib.pyplot as plt                      # plotting commands
import numpy as np                                   # number and array tools

SHOW = [("bulk", "solid tungsten", "#257de0"), ("spread10", "10 nm strands", "#f47230"), ("mixed20", "20 nm strands", "#00b894")]
SPEED = {1e-3: "Ion beam speed (0.001 dpa/s)", 1e-5: "In between (0.00001 dpa/s)", 1e-7: "Reactor speed (0.0000001 dpa/s)"}
STICK = {0.0: "Vacancies move alone", 0.3: "Vacancies form clusters"}
FLOOR = 0.1                                          # anything lower is drawn here, since a log axis can't show zero

runs = defaultdict(list)                             # (system, rate, sticking, temperature) -> vacancy counts
for r in csv.DictReader(open("data/kmc_fast_overnight.csv")):
    runs[r["system"], float(r["rate"]), float(r["eb"]), float(r["T"])].append(float(r["appm"]))
temps = sorted({k[3] for k in runs})                 # all the temperatures
mean = lambda s, rate, eb: np.array([np.mean(runs[s, rate, eb, T]) for T in temps])  # average over seeds


def crossover(rate, eb, system):
    """Temperature where this system drops below bulk (straight line between points on a log scale)."""
    gap = np.log(np.maximum(mean(system, rate, eb), FLOOR)) - np.log(np.maximum(mean("bulk", rate, eb), FLOOR))
    for i in range(len(temps) - 1):
        if gap[i] > 0 >= gap[i + 1]:
            return temps[i] + (temps[i + 1] - temps[i]) * gap[i] / (gap[i] - gap[i + 1])
    return None if gap[0] > 0 else temps[0]          # already better at the coldest temperature


fig, axes = plt.subplots(2, 3, figsize=(14, 8), sharex=True, sharey=True)
for row, (eb, stick) in zip(axes, STICK.items()):    # top: no clusters, bottom: clusters
    for ax, (rate, speed) in zip(row, SPEED.items()):  # left to right: slower damage
        for system, label, color in SHOW:
            ax.plot(temps, np.maximum(mean(system, rate, eb), FLOOR), color=color, lw=2, marker="o", ms=6, label=label)
        ax.set_yscale("log")
        ax.set_ylim(FLOOR * 0.7, 4e4)
        ax.set_title(f"{speed}\n{stick}", fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#e1e0d9", lw=0.8)
        ax.set_axisbelow(True)
        ax.set_yticks([0.1, 1, 10, 100, 1000, 10000], ["0", "1", "10", "100", "1,000", "10,000"])
for ax in axes[1]:
    ax.set_xlabel("Temperature (K)")
for ax in axes[:, 0]:
    ax.set_ylabel("Vacancies per million atoms")
axes[0, 0].legend(frameon=False, loc="lower left")
fig.tight_layout()
fig.savefig("figures/kmc_fast.png", dpi=150, facecolor="white")
print("Saved figures/kmc_fast.png\n\nTemperature where each one starts beating bulk:")
for eb, stick in STICK.items():
    for rate in SPEED:
        print(f"  {stick:<24}{rate:g} dpa/s: " + ", ".join(f"{label} {'never' if (t := crossover(rate, eb, s)) is None else f'{t:.0f} K'}" for s, label, _ in SHOW[1:]))
