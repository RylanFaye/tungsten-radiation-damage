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
    for temp, color, mark, side in ((300, BLUE, "o", -0.22), (900, ORANGE, "^", 0.22)):  # cold on the left, hot on the right
        hits = sorted((r for r in rows if r["type"] == kind and int(r["temperature_K"]) == temp), key=lambda r: int(r["buried_gaps"]))  # lowest first
        y = np.array([int(r["buried_gaps"]) for r in hits])      # missing atoms per hit
        shift = []                                               # how far each dot moves sideways
        for k, b in enumerate(y):                                # put each dot in the first free spot next to the others
            taken = [shift[j] for j in range(k) if abs(y[j] - b) < 5.5]  # spots used by dots at about the same height
            shift.append(next(s for s in (0, -0.055, 0.055, -0.11, 0.11, -0.165, 0.165) if s not in taken))
        x = i + side + np.array(shift)
        ax.scatter(x, y, s=42, color=color, marker=mark, alpha=0.85, linewidths=0, zorder=3)  # one mark per hit
        ax.plot([i + side - 0.18, i + side + 0.18], [y.mean()] * 2, color="black", lw=2, zorder=4)  # black line = average
        for r, a, b in zip(hits, x, y):                          # ring the hits that also blew a big crater
            if int(r["crater_atoms_under_top_layer"]) >= 50:     # missing atoms joined to a hole in the surface
                ax.scatter([a], [b], s=130, facecolors="none", edgecolors="black", linewidths=1.2, zorder=5)  # the ring
ax.scatter([], [], color=BLUE, marker="o", s=42, label="300 K")  # legend entries
ax.scatter([], [], color=ORANGE, marker="^", s=42, label="900 K")
ax.plot([], [], color="black", lw=2, label="average")
ax.scatter([], [], s=110, facecolors="none", edgecolors="black", linewidths=1.2, label="also left a crater of 50 or more")
ax.set_xticks(range(3), ["Solid", "20 nm strand", "Nanocrystalline,\n20 nm grains"])  # names under the groups
ax.set_xlim(-0.55, 2.55)
ax.set_ylim(0, 1.08 * max(int(r["buried_gaps"]) for r in rows))  # leave a little room on top
ax.set_ylabel("Atoms missing inside, per 40 keV hit")
n = sum(r["type"] == "20 nm strand" and r["temperature_K"] == "300" for r in rows)  # cold strand hits so far
ax.set_title(f"Atoms left missing by each 40 keV hit ({len(rows)} hits, {n} of them in cold strands)", loc="left", fontsize=11)
ax.spines[["top", "right"]].set_visible(False)                   # cleaner frame
ax.grid(axis="y", color="#e6e6e6", lw=0.8)                       # light guide lines
ax.set_axisbelow(True)
ax.legend(loc="upper right", fontsize=9, frameon=True, facecolor="white", edgecolor="none", framealpha=1)
fig.savefig("figures/real_hits.png", dpi=200, bbox_inches="tight", facecolor="white")
print("saved figures/real_hits.png")
