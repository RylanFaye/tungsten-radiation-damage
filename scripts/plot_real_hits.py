#!/usr/bin/env python3
"""
plot_real_hits.py: missing atoms left inside the metal by every 40 keV hit (Mason force model).

Reads data/real_hits.csv (from count_real_hits.py).
Usage: python scripts/plot_real_hits.py
"""
import csv                                                       # reads tables
import matplotlib                                                # plotting library
matplotlib.use("Agg")                                            # save to a file instead of opening a window
import matplotlib.pyplot as plt                                  # plotting commands
import numpy as np                                               # number tools

rows = list(csv.DictReader(open("data/real_hits.csv")))          # every hit so far, 40 keV each
BLUE, ORANGE = "#1f6fb4", "#b5500f"                              # 300 K, 900 K
kinds = ["solid", "20 nm strand", "nanocrystalline"]             # left to right
fig, ax = plt.subplots(figsize=(7.5, 4.4))                       # one wide chart
for i, kind in enumerate(kinds):                                 # one group per kind of tungsten
    for temp, color, mark, side in ((300, BLUE, "o", -0.2), (900, ORANGE, "^", 0.2)):  # cold on the left, hot on the right
        hits = sorted((r for r in rows if r["type"] == kind and int(r["temperature_K"]) == temp), key=lambda r: int(r["buried_gaps"]))  # lowest first
        y = np.array([int(r["buried_gaps"]) for r in hits])      # missing atoms per hit
        step = [-0.05, 0.05] if len(y) <= 6 else [0, -0.06, 0.06, -0.12, 0.12]  # more hits need more columns
        x = i + side + np.resize(step, len(y))                   # zigzag so dots don't hide each other
        ax.scatter(x, y, s=42, color=color, marker=mark, alpha=0.85, linewidths=0, zorder=3)  # one mark per hit
        ax.plot([i + side - 0.15, i + side + 0.15], [y.mean()] * 2, color="black", lw=2, zorder=4)  # black line = average
        for r, a, b in zip(hits, x, y):                          # ring the hits that also blew a big crater
            crater = int(r["crater_atoms_under_top_layer"])      # missing atoms joined to a hole in the surface
            if crater >= 50:
                ax.scatter([a], [b], s=170, facecolors="none", edgecolors="black", linewidths=1.2, zorder=5)  # the ring
                spot = (a - 0.12, b + 2) if side < 0 else (i + side, b + 9)  # cold label to the left, hot label above
                if len(y) <= 6:                                  # with more hits the labels would pile up
                    ax.text(*spot, f"+ {crater} in a crater", fontsize=9, ha="right" if side < 0 else "center", va="center")  # crater size
ax.scatter([], [], color=BLUE, marker="o", s=42, label="300 K")  # legend entries
ax.scatter([], [], color=ORANGE, marker="^", s=42, label="900 K")
ax.plot([], [], color="black", lw=2, label="average")
ax.scatter([], [], s=110, facecolors="none", edgecolors="black", linewidths=1.2, label="also left a big crater")
ax.set_xticks(range(3), ["Solid", "20 nm strand", "Nanocrystalline,\n20 nm grains"])  # names under the groups
ax.set_xlim(-0.55, 2.55)
ax.set_ylim(0, 1.08 * max(int(r["buried_gaps"]) for r in rows))  # leave a little room on top
ax.set_ylabel("Atoms missing inside, per 40 keV hit")
n = sum(r["type"] == "20 nm strand" and r["temperature_K"] == "300" for r in rows)  # cold strand hits so far
ax.set_title(f"Atoms left missing by each 40 keV hit ({n} hits in cold strands)", loc="left", fontsize=11)
ax.spines[["top", "right"]].set_visible(False)                   # cleaner frame
ax.grid(axis="y", color="#e6e6e6", lw=0.8)                       # light guide lines
ax.set_axisbelow(True)
ax.legend(frameon=False, loc="upper right", fontsize=9)
fig.savefig("figures/real_hits.png", dpi=200, bbox_inches="tight", facecolor="white")
print("saved figures/real_hits.png")
