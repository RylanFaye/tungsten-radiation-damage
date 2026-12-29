#!/usr/bin/env python3
"""
How big do voids get in solid tungsten and in thin strands?

Neutrons keep making loose vacancies. Each one wanders until it finds a void (which grows) or a
surface (where it disappears). Strand surfaces are close by, so they steal vacancies from the voids.

One number is fitted: how many of the displaced atoms end up as loose vacancies. It is set so solid
tungsten matches the 900 C measurement, then checked against the other temperatures.
Void data: neutron-irradiated tungsten, 0.86-0.93 dpa, https://publikationen.bibliothek.kit.edu/1000151465/149582032

Usage: python scripts/void_growth.py
"""
import csv                                           # saves the table

import matplotlib                                    # plotting library
matplotlib.use("Agg")                                # save to a file instead of opening a window
import matplotlib.pyplot as plt                      # plotting commands
import numpy as np                                   # number and array tools

# ---------- measurements: temperature (C) -> dose (dpa), void width (nm), voids per cubic meter, % of metal that is void ----------
MEASURED = {600: (0.922, 6.8, 3.7e22, 0.61), 900: (0.902, 5.0, 6.7e22, 0.44), 1000: (0.925, 6.2, 6.2e22, 0.77),
            1100: (0.922, 11.3, 1.2e22, 0.91), 1200: (0.862, 4.5, 8.5e22, 0.32)}

# ---------- settings ----------
SEED = 0.5e-9                                        # voids start with this radius in meters (about 30 vacancies)
GRAIN = 1000                                         # grain size of solid tungsten in nanometers (same as the KMC)
STRANDS = [10, 20, 50, 100]                          # strand thickness in nanometers
MD_STRAND, MD_BULK = 21.0, 10.6                      # vacancies left per cascade in your MD (Mason model): 10 nm strand vs bulk
YEAR_DOSE = 4.7                                      # dpa in one year in your tokamak model


def surface_pull(size):
    """How strongly the nearest surface pulls in vacancies. size = strand thickness in nm, or None for solid."""
    if size is None:
        return 60 / (GRAIN * 1e-9) ** 2              # grain boundaries far away
    return 8 / (size / 2 * 1e-9) ** 2                # round strand: 4x stronger every time it gets 2x thinner


def extra_vacancies(size):
    """Your MD showed cascades near a surface strand more vacancies. Returns how many times more than bulk."""
    near = 1 - max(0, 1 - 10 / size) ** 2            # share of the strand within 5 nm of its surface
    return (near * MD_STRAND + (1 - near) * MD_BULK) / MD_BULK


def grow(dose, voids, supply, pull, steps=20000):
    """Grow the voids up to this dose. Returns doses, % of metal that is void, and void width in nm."""
    volume = 4 / 3 * np.pi * SEED**3 * voids         # share of the metal that is void at the start
    step = dose / steps                              # dose added each step
    doses, share, width = [0.0], [100 * volume], [2e9 * SEED]
    for i in range(steps):
        radius = (3 * volume / (4 * np.pi * voids)) ** (1 / 3)  # current void radius
        void_pull = 4 * np.pi * radius * voids       # bigger voids pull in more vacancies
        volume += supply * step * void_pull / (void_pull + pull)  # the voids' share of the new vacancies
        if (i + 1) % 100 == 0:                       # save a point now and then
            doses.append((i + 1) * step); share.append(100 * volume); width.append(2e9 * radius)
    return np.array(doses), np.array(share), np.array(width)


# ---------- fit the one unknown number to 900 C ----------
dose, _, voids, target = MEASURED[900]               # the measurement we match
low, high = 1e-5, 1.0                                # the answer is somewhere in between
for _ in range(60):                                  # keep cutting the range in half
    middle = (low * high) ** 0.5
    if grow(dose, voids, middle, surface_pull(None), 2000)[1][-1] > target:
        high = middle
    else:
        low = middle
supply = middle                                      # loose vacancies per displaced atom
print(f"Loose vacancies per displaced atom: {100 * supply:.2f}% (fitted at 900 C)\n")

# ---------- check it against the other temperatures ----------
print("Solid tungsten, % of the metal that is void\n  Temp    measured   model")
for temp, (d, width, n, share) in MEASURED.items():
    print(f"{temp:>5} C{share:>10.2f}{grow(d, n, supply, surface_pull(None))[1][-1]:>9.2f}{'   (fitted)' if temp == 900 else ''}")

# ---------- solid vs strands, using the 900 C void count ----------
cases = [("solid", None, 1.0, 1.0)] + [(f"{s} nm", s, 1.0, extra_vacancies(s)) for s in STRANDS]
rows = []
print(f"\nVoids at 900 C. Low = same vacancy supply as solid, high = extra vacancies from the MD")
print(f"{'':<8}{'at 0.9 dpa (tested range)':>28}{f'after 1 year, {YEAR_DOSE} dpa':>28}")
fig, ax = plt.subplots(figsize=(8.5, 5))
colors = {"solid": "#257de0", "10 nm": "#f47230", "20 nm": "#00b894", "50 nm": "#9b6bd3", "100 nm": "#b8860b"}
for name, size, few, many in cases:
    a = grow(YEAR_DOSE, voids, supply * few, surface_pull(size))   # low estimate
    b = grow(YEAR_DOSE, voids, supply * many, surface_pull(size))  # high estimate
    now = [np.interp(dose, x[0], x[1]) for x in (a, b)]            # value at 0.9 dpa
    show = lambda lo, hi: f"{lo:.3f}%" if size is None else f"{lo:.3f} to {hi:.3f}%"
    print(f"{name:<8}{show(*now):>28}{show(a[1][-1], b[1][-1]):>28}")
    rows.append([name, f"{many:.2f}", f"{now[0]:.4f}", f"{now[1]:.4f}", f"{a[1][-1]:.4f}", f"{b[1][-1]:.4f}"])
    if size == 100:                                  # keep the plot simple
        continue
    if size is None:
        ax.plot(a[0], a[1], color=colors[name], lw=2.5, label="solid tungsten")
    else:
        ax.fill_between(a[0], a[1], b[1], color=colors[name], alpha=0.35, lw=0, label=f"{name} strands")
        ax.plot(b[0], b[1], color=colors[name], lw=1.5)
for temp, (d, width, n, share) in MEASURED.items():  # the real measurements
    ax.scatter(d, share, s=45, color="white", edgecolor="#191919", zorder=5, label="measured, solid (600-1200 C)" if temp == 600 else None)
ax.axvline(0.93, color="#999999", lw=1, ls="--")     # beyond this there is no data
ax.text(0.97, 2.46, "no measurements past here", fontsize=9, color="#666666", va="top")
ax.set_xlim(0, YEAR_DOSE); ax.set_ylim(0, 2.5)
ax.set_xlabel("Damage (dpa)"); ax.set_ylabel("Share of the metal that is void (%)")
ax.set_title("Void growth in solid tungsten and thin strands")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#e1e0d9", lw=0.8); ax.set_axisbelow(True)
ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5))
fig.savefig("figures/void_growth.png", dpi=150, bbox_inches="tight", facecolor="white")
with open("data/void_growth.csv", "w", newline="") as f:
    csv.writer(f).writerows([["case", "extra_vacancies", "low_pct_0.9dpa", "high_pct_0.9dpa", "low_pct_4.7dpa", "high_pct_4.7dpa"]] + rows)
print("\nSaved figures/void_growth.png and data/void_growth.csv")
