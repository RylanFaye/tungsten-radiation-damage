"""
recoil_energies.py: how hard do fusion neutrons really hit the tungsten atoms in the wall?

Uses the neutron energies from the tokamak run (neutron_spectrum_w.csv) and the tungsten data files OpenMC uses.
It follows random collisions, works out how hard each tungsten atom gets hit, and adds up the damage.

Usage (in the OpenMC environment, it needs h5py):
  python recoil_energies.py --data folder/with/W182.h5 --spectrum neutron_spectrum_w.csv --flux 9.3217e14
"""
import argparse                                                  # reads the options you type
from pathlib import Path                                         # file paths
import h5py                                                      # opens the nuclear data files
import numpy as np                                               # number tools

ap = argparse.ArgumentParser()                                   # set up the options
ap.add_argument("--data", type=Path, required=True, help="folder with W182.h5, W183.h5, W184.h5 and W186.h5")
ap.add_argument("--spectrum", type=Path, default=Path("neutron_spectrum_w.csv"))
ap.add_argument("--flux", type=float, default=9.3217e14, help="neutrons per cm2 per second in the wall")
ap.add_argument("--out", type=Path, default=Path("."), help="folder for the figure and table")
a = ap.parse_args()                                              # read them

SHARES = {"W182": 0.2650, "W183": 0.1431, "W184": 0.3064, "W186": 0.2843}  # how much of natural tungsten is each kind
YEAR = 3.156e7                                                   # seconds in a year
ED = 90                                                          # energy needed to knock a tungsten atom loose, in eV
rng = np.random.default_rng(3)                                   # fixed seed, so you get the same answer every time

# ---------- the neutrons ----------
low, high, flux = np.genfromtxt(a.spectrum, delimiter=",", skip_header=1).T  # energy groups and how many neutrons are in each
flux = a.flux * flux / flux.sum()                                # turn into neutrons per cm2 per second
STEPS = 60                                                       # energies to try inside each group
part = (np.arange(STEPS) + 0.5) / STEPS                          # evenly spaced from 0 to 1
grid = np.exp(np.log(low)[:, None] + part * np.log(high / low)[:, None])  # the energies
grid[-1] = 14.1e6                                                # the top group is nearly all fresh 14.1 MeV neutrons
energy, weight = grid.ravel(), np.repeat(flux / STEPS, STEPS)    # one long list, with the neutrons at each energy


def edges(table):                                                # where each table starts and stops
    return np.append(table.attrs["offsets"], table.shape[1])


def pick_table(points, e):                                       # each energy sits between two tables: which ones, and how far along
    i = np.clip(np.searchsorted(points, e) - 1, 0, len(points) - 2)
    return i, np.clip((e - points[i]) / (points[i + 1] - points[i]), 0, 1)


def bounce_angle(d, e):                                          # random bounce direction (cosine) for a simple bounce
    points, mu, cut = d["angle/energy"][()], d["angle/mu"][()], edges(d["angle/mu"])
    i, f = pick_table(points, e)
    use = np.where(rng.random(len(e)) < f, i + 1, i)             # pick one of the two nearest tables
    r, out = rng.random(len(e)), np.empty(len(e))
    for k in np.unique(use):
        m, s = use == k, slice(cut[k], cut[k + 1])
        out[m] = np.interp(r[m], mu[2, s], mu[0, s])             # look the random number up in the table
    return out


def leaving_neutron(d, e):                                       # random energy and direction of a neutron that boils off
    points, eo, mu, cut = d["energy"][()], d["energy_out"][()], d["mu"][()], edges(d["energy_out"])
    i, f = pick_table(points, e)
    r, r2, upper = rng.random(len(e)), rng.random(len(e)), rng.random(len(e)) < f
    e_out, cos = np.empty(len(e)), np.empty(len(e))
    for k in np.unique(i):
        m = np.flatnonzero(i == k)
        below, above = slice(cut[k], cut[k + 1]), slice(cut[k + 1], cut[k + 2])
        e_out[m] = (1 - f[m]) * np.interp(r[m], eo[2, below], eo[0, below]) + f[m] * np.interp(r[m], eo[2, above], eo[0, above])
        for s, mm in ((below, m[~upper[m]]), (above, m[upper[m]])):  # directions come from one table or the other
            row = np.clip(np.searchsorted(eo[2, s], r[mm]), 0, s.stop - s.start - 1)
            for j in np.unique(row):
                t = mu[:, int(eo[4, s][j]):int(eo[4, s][j]) + 400]   # the direction table for this energy
                n = int(np.argmax(t[2] >= 1 - 1e-9)) + 1         # it ends where the total reaches 1
                q = mm[row == j]
                cos[q] = np.interp(r2[q], t[2, :n], t[0, :n])
    return e_out, cos


# ---------- the collisions ----------
hits, rates = [], []                                             # hit energy in eV, and hits per atom per second
for name, share in SHARES.items():                               # each kind of tungsten
    g = h5py.File(a.data / f"{name}.h5", "r")[name]              # open its data file
    A = float(g.attrs["atomic_weight_ratio"])                    # how many times heavier than a neutron
    temp = "900K" if "900K" in g["energy"] else sorted(g["energy"])[0]   # hot data if there is any
    for label in g["reactions"]:                                 # each thing a neutron can do
        mt = int(label[-3:])                                     # its code number
        if not (mt in (2, 16, 17) or 51 <= mt <= 91):            # bounce, two or three neutrons out, or bounce that excites the atom
            continue
        re = g["reactions"][label]
        xs = re[f"{temp}/xs"]                                    # how likely it is at each energy
        start = int(xs.attrs.get("threshold_idx", 0))
        rate = share * np.interp(energy, g["energy"][temp][()][start:], xs[()], left=0) * 1e-24 * weight
        if rate.sum() <= 0:                                      # never happens with these neutrons
            continue
        n = 600000 if mt == 2 else 120000                        # collisions to follow
        chance = 0.5 * rate / rate.sum() + 0.5 * rate * energy / (rate * energy).sum()  # look at energetic ones more often
        k = rng.choice(len(energy), n, p=chance)                 # pick the collisions
        e, d = energy[k], re["product_0/distribution_0"]
        if mt == 2 or mt <= 90 and mt > 50:                      # two things in, two things out: billiard balls
            left = np.sqrt(np.clip(1 + (A + 1) / A * float(re.attrs["Q_value"]) / e, 0, None))  # speed kept after the bounce
            hit = A * e / (1 + A) ** 2 * (1 + left**2 - 2 * left * bounce_angle(d, e))
        else:                                                    # the atom swallows the neutron, then spits out 1, 2 or 3
            push = np.zeros((n, 3))                              # push carried away by the neutrons that leave
            for _ in range({91: 1, 16: 2, 17: 3}[mt]):
                e_out, cos = leaving_neutron(d, e)
                turn, side = 2 * np.pi * rng.random(n), np.sqrt(np.clip(1 - cos**2, 0, None))
                push += np.sqrt(2 * np.clip(e_out, 0, None))[:, None] * np.stack([side * np.cos(turn), side * np.sin(turn), cos], 1)
            speed = -push / A                                    # the atom gets pushed the other way
            speed[:, 2] += np.sqrt(2 * e) / (1 + A)              # plus the push from the neutron it swallowed
            hit = 0.5 * A * (speed**2).sum(1)
        hits.append(hit); rates.append(rate[k] / chance[k] / n)  # save, and undo the "look more often" trick
hits, rates = np.concatenate(hits), np.concatenate(rates)

# ---------- the damage ----------
eps = hits / (30.724 * 74**2 * np.sqrt(2) * 74 ** (1 / 3) * 2)   # Lindhard's scaled energy for tungsten hitting tungsten
drag = 0.133745 * 74 ** (1 / 6) * np.sqrt(74 / 183.84)           # how much goes into electrons
moving = hits / (1 + drag * (3.4008 * eps ** (1 / 6) + 0.40244 * eps**0.75 + eps))  # energy left for moving atoms
knocked = np.where(moving < ED, 0, np.where(moving < ED / 0.4, 1, 0.8 * moving / (2 * ED)))  # atoms knocked loose (NRT)
damage = rates * knocked                                         # damage per atom per second
order = np.argsort(hits)                                         # smallest hit first
real = rates * (moving > ED)                                     # hits that can knock an atom loose
share_hits = np.cumsum(real[order]) / real.sum()                 # running share of the hits
share_damage = np.cumsum(damage[order]) / damage.sum()           # running share of the damage
print(f"Damage: {damage.sum() * YEAR:.2f} dpa per year")
print(f"Half of the damage comes from hits above {hits[order][np.searchsorted(share_damage, 0.5)] / 1000:.0f} keV")
for kev in (1, 10, 50, 100, 200):
    j = np.searchsorted(hits[order], kev * 1000) - 1
    print(f"Hits up to {kev:3d} keV: {100 * share_hits[j]:5.1f}% of the hits, {100 * share_damage[j]:5.1f}% of the damage")
x = np.geomspace(150, hits.max(), 400)                           # energies for the table
j = np.clip(np.searchsorted(hits[order], x) - 1, 0, None)
np.savetxt(a.out / "reactor_hit_energies.csv", np.column_stack([x / 1000, 100 * share_hits[j], 100 * share_damage[j]]), delimiter=",",
           header="hit_energy_keV,percent_of_hits_up_to_this,percent_of_damage_up_to_this", comments="", fmt="%.4g")
print("Saved reactor_hit_energies.csv")
