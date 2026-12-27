#!/usr/bin/env python3
"""
Do thin tungsten strands survive the heat, or do they slowly merge and thicken?

Atoms crawl along a hot surface and smooth it out, so thin strands get thicker over time.
For this process, thickness to the 4th power grows steadily with time, and heat speeds it up a lot
(3.14 eV, measured on heated tungsten tips, Phys. Rev. 119, 85).

The speed is set by one experiment: tungsten "fuzz" baked at 1273 K had fewer, thicker strands after 80 minutes
and had lost about half its height after 160 minutes (Wong et al. 2020, doi.org/10.1016/j.nme.2020.100730).
Fuzz strands are usually quoted as 30 to 50 nm wide, so there is a fast and a slow estimate.
It is then checked against the same paper's samples at 1073, 1173 and 1423 K.

Usage: python scripts/strand_heat.py
"""
import csv                                           # saves the table

import matplotlib                                    # plotting library
matplotlib.use("Agg")                                # save to a file instead of opening a window
import matplotlib.pyplot as plt                      # plotting commands
import numpy as np                                   # number and array tools

KB = 8.617e-5                                        # turns temperature into energy (eV per kelvin)
ENERGY = 3.14                                        # energy for atoms to crawl along the surface, in eV
FUZZ_TEMP = 1273                                     # temperature of the experiment in kelvin
FAST, SLOW = (50, 80), (30, 160)                     # (strand width in nm, minutes until clearly changed)
MINUTE, DAY, YEAR = 1, 1440, 525600                  # everything is in minutes


def lifetime(width, temp, speed):
    """Minutes until a strand this wide is clearly changed at this temperature."""
    heat = temp / FUZZ_TEMP * np.exp(ENERGY / KB * (1 / temp - 1 / FUZZ_TEMP))  # colder = much slower
    fuzz_width, minutes = speed
    return minutes * (width / fuzz_width) ** 4 * heat  # 2x thicker lasts 16x longer


def thickness(start, temp, time, speed):
    """Strand thickness in nm after this much time."""
    return start * (1 + time / lifetime(start, temp, speed)) ** 0.25


def nice(minutes):
    """Turn minutes into something readable."""
    for size, name in ((YEAR, "years"), (DAY, "days"), (60, "hours")):
        if minutes >= size:
            return f"{minutes / size:,.0f} {name}" if minutes / size >= 10 else f"{minutes / size:.1f} {name}"
    return f"{minutes:.0f} min"


print("Check: 40 minute bakes from the same paper (30-50 nm strands)")  # these were not used to set the speed
for temp, seen in ((1073, "350 -> 340 nm tall, barely changed"), (1173, "360 -> 285 nm tall, started shrinking"), (1423, "350 -> under 20 nm, gone")):
    print(f"  {temp} K: model says it takes {nice(lifetime(30, temp, FAST))} to {nice(lifetime(50, temp, SLOW))}   measured: {seen}")

rows, temps = [], [800, 850, 900, 950, 1000, 1100, 1200]
print("\nStrand thickness after 1 year and 5 years (nm)")
print(f"{'Temp':>7}" + "".join(f"{f'{s} nm, 1 yr':>16}{f'{s} nm, 5 yr':>16}" for s in (10, 20, 50)))
for temp in temps:
    line = f"{temp:>5} K"
    for start in (10, 20, 50):
        for years in (1, 5):
            low, high = thickness(start, temp, years * YEAR, SLOW), thickness(start, temp, years * YEAR, FAST)
            line += f"{f'{low:.0f} to {high:.0f}':>16}"
            rows.append([temp, start, years, f"{low:.1f}", f"{high:.1f}"])
    print(line)
print("\nTime until 20 nm strands clearly start to thicken:")
for temp in temps:
    print(f"  {temp} K: {nice(lifetime(20, temp, FAST))} to {nice(lifetime(20, temp, SLOW))}")

T = np.linspace(700, 1250, 300)                      # temperatures for the plot
fig, ax = plt.subplots(figsize=(8.5, 5))
for start, color in ((50, "#257de0"), (20, "#00b894"), (10, "#f47230")):
    ax.fill_between(T, thickness(start, T, YEAR, SLOW), thickness(start, T, YEAR, FAST), color=color, alpha=0.35, lw=0, label=f"started at {start} nm")
    ax.plot(T, thickness(start, T, YEAR, FAST), color=color, lw=1.5)
ax.set_yscale("log"); ax.set_yticks([10, 20, 50, 100, 200, 500], ["10", "20", "50", "100", "200", "500"]); ax.minorticks_off()
ax.set_xlim(700, 1250); ax.set_ylim(8, 500)
ax.set_xlabel("Temperature (K)"); ax.set_ylabel("Strand thickness after 1 year (nm)")
ax.set_title("Hot strands slowly merge and thicken")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#e1e0d9", lw=0.8); ax.set_axisbelow(True)
ax.legend(frameon=False, loc="upper left")
fig.savefig("figures/strand_heat.png", dpi=150, bbox_inches="tight", facecolor="white")
with open("data/strand_heat.csv", "w", newline="") as f:
    csv.writer(f).writerows([["temp_K", "start_nm", "years", "low_nm", "high_nm"]] + rows)
print("\nSaved figures/strand_heat.png and data/strand_heat.csv")
