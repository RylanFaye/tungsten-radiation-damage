"""
plot_compare.py: missing atoms left by every 10 keV hit, old force model next to the new one.

Reads data/mason_compare.csv (from count_hits.py) and data/md_multi_cascades.csv (from analyze_multi.py).
Usage: python scripts/plot_compare.py
"""
import csv                                                       # reads tables
import matplotlib                                                # plotting library
matplotlib.use("Agg")                                            # save to a file instead of opening a window
import matplotlib.pyplot as plt                                  # plotting commands
import numpy as np                                               # number tools

new = list(csv.DictReader(open("data/mason_compare.csv")))       # the 72 hits with the Mason model
old = [int(r["vac_core"]) for r in csv.DictReader(open("data/md_multi_cascades.csv")) if "09_near_surface" in r["run"]]  # same strand spots, Zhou model


def pick(kind, temp):
    """Missing atoms for one kind of tungsten at one temperature."""
    return [int(r["missing_inside"]) for r in new if r["type"] == kind and int(r["temperature_K"]) == temp]


GRAY, BLUE, ORANGE = "#8a8a8a", "#1f6fb4", "#b5500f"             # old model, 300 K, 900 K
columns = [("Strand,\nold model", old, GRAY, "s", 0.0),          # label, values, color, marker, position
           ("20 nm strand", pick("20 nm strand", 300), BLUE, "o", 1.35), ("", pick("20 nm strand", 900), ORANGE, "^", 1.85),
           ("Solid", pick("solid", 300), BLUE, "o", 3.05), ("", pick("solid", 900), ORANGE, "^", 3.55),
           ("Nanocrystalline", pick("nanocrystalline", 300), BLUE, "o", 4.75), ("", pick("nanocrystalline", 900), ORANGE, "^", 5.25)]
fig, ax = plt.subplots(figsize=(7.5, 4.2))                       # one wide chart
rng = np.random.default_rng(2)                                   # small sideways nudges so dots don't hide each other
for name, v, color, mark, x in columns:
    ax.scatter(x + rng.uniform(-0.12, 0.12, len(v)), v, s=30, color=color, marker=mark, alpha=0.8, linewidths=0, zorder=3)  # one dot per hit
    ax.plot([x - 0.2, x + 0.2], [np.median(v)] * 2, color="black", lw=2, zorder=4)  # black line = the middle value
ax.scatter([], [], color=BLUE, marker="o", s=30, label="Mason model, 300 K")  # legend entries
ax.scatter([], [], color=ORANGE, marker="^", s=30, label="Mason model, 900 K")
ax.scatter([], [], color=GRAY, marker="s", s=30, label="Zhou model, 300 K")
ax.set_xticks([0, 1.6, 3.3, 5.0], ["20 nm strand,\nold model", "20 nm strand", "Solid", "Nanocrystalline"])  # names under the groups
ax.set_ylabel("Atoms missing inside, per hit")
ax.set_ylim(0, 95)
ax.set_title("With the newer force model, strands lose about as many atoms as solid", loc="left", fontsize=11)
ax.spines[["top", "right"]].set_visible(False)                   # cleaner frame
ax.grid(axis="y", color="#e6e6e6", lw=0.8)                       # light guide lines
ax.set_axisbelow(True)
ax.legend(frameon=False, loc="upper right", fontsize=9)
fig.savefig("figures/mason_compare.png", dpi=200, bbox_inches="tight", facecolor="white")
print("saved figures/mason_compare.png")
