"""
build_strand.py: one 20 nm tungsten strand with one 10 keV hit, at a chosen depth.

My earlier 20 nm hits all started in the middle of a strand. These 12 start at random spots,
so together they cover the whole strand. It is split into three rings of equal area:
  outer  0 to 1.8 nm deep     5 hits
  middle 1.8 to 4.2 nm deep   5 hits
  inner  4.2 to 10 nm deep    2 hits (the 4 older hits already cover the center)

Writes data.W, points.txt and setup.in, the same files build_structure.py makes, so
analyze_multi.py works without changes. The whole strand is saved, not just a ball around the hit.

Usage: python scripts/build_strand.py --hit 1 --out lammps/09_near_surface/hit01
       python scripts/build_strand.py --list
"""
import argparse                                                  # reads the options you type
from pathlib import Path                                         # file paths
import numpy as np                                               # number tools

A0 = 3.1648                                                      # tungsten lattice constant in angstroms, same as build_structure.py
R = 100.0                                                        # strand radius in angstroms (20 nm wide)
NXY, NZ = 88, 64                                                 # box size in lattice cells: 27.9 nm wide, 20.3 nm long
RFREE = 70.0                                                     # atoms closer than this to the hit get no thermostat, same as before
RINGS = {"outer": (8.165, 10.0), "middle": (5.774, 8.165), "inner": (0.0, 5.774)}  # ring edges in nm from the center line
ORDER = ["outer", "middle", "outer", "middle", "inner", "outer", "middle", "outer", "middle", "inner", "outer", "middle"]  # mixed up, so you can stop early


def hit_list():
    """The 12 start points: ring name, distance from the center line in angstroms, and angle."""
    rng = np.random.default_rng(20)                              # fixed seed, so the list never changes
    turn = {name: rng.uniform(0, 2 * np.pi) for name in RINGS}   # random starting angle for each ring
    seen = {name: 0 for name in RINGS}                           # how many hits each ring has so far
    hits = []                                                    # results go here
    for name in ORDER:                                           # go through the 12 hits
        lo, hi = RINGS[name]                                     # inner and outer edge of this ring
        r = 10 * np.sqrt(rng.uniform(lo**2, hi**2))              # random distance, evenly spread over the ring's area
        angle = turn[name] + 2 * np.pi * seen[name] / ORDER.count(name)  # spread the hits around the strand
        seen[name] += 1                                          # count it
        hits.append((name, r, angle % (2 * np.pi)))              # save it
    return hits


def main():
    ap = argparse.ArgumentParser()                               # set up the options
    ap.add_argument("--hit", type=int, help="which hit to build, 1 to 12")
    ap.add_argument("--out", help="folder to write")
    ap.add_argument("--list", action="store_true", help="just show the 12 hits")
    a = ap.parse_args()                                          # read them
    hits = hit_list()                                            # the 12 start points
    if a.list:                                                   # only show the list
        for k, (name, r, angle) in enumerate(hits, 1):
            print(f"hit {k:2d}  {name:<7} {(R - r) / 10:5.2f} nm deep  angle {np.degrees(angle):5.0f}")
        return
    name, r, angle = hits[a.hit - 1]                             # the one you asked for

    # ---- build the strand ----
    g = np.stack(np.meshgrid(np.arange(NXY), np.arange(NXY), np.arange(NZ), indexing="ij"), -1).reshape(-1, 3) * A0  # cell corners
    pos = np.concatenate([g, g + A0 / 2])                        # bcc: one atom on the corner, one in the middle
    lx, lz = NXY * A0, NZ * A0                                   # box size in angstroms
    c = lx / 2                                                   # the strand's center line
    pos = pos[(pos[:, 0] - c) ** 2 + (pos[:, 1] - c) ** 2 < R**2]  # keep only atoms inside the strand
    want = np.array([c + r * np.cos(angle), c + r * np.sin(angle), lz / 2])  # where the hit should start
    pka = int(np.argmin(np.linalg.norm(pos - want, axis=1)))     # closest real atom to that spot
    p = pos[pka]                                                 # its position
    depth = R - np.hypot(p[0] - c, p[1] - c)                     # how deep it sits below the surface

    # ---- write the files ----
    out = Path(a.out)                                            # output folder
    out.mkdir(parents=True, exist_ok=True)                       # make it if needed
    info = f"20 nm strand, hit {a.hit} ({name} ring, {depth / 10:.2f} nm deep)"  # one-line description
    with open(out / "data.W", "w") as f:                         # atom positions for LAMMPS
        f.write(f"# {info}\n\n{len(pos)} atoms\n1 atom types\n\n")
        f.write(f"0 {lx:.6f} xlo xhi\n0 {lx:.6f} ylo yhi\n0 {lz:.6f} zlo zhi\n\nMasses\n\n1 183.84\n\nAtoms # atomic\n\n")
        np.savetxt(f, np.column_stack([np.arange(1, len(pos) + 1), np.ones(len(pos)), pos]), fmt="%d %d %.4f %.4f %.4f")
    with open(out / "points.txt", "w") as f:                     # where the hit starts
        f.write("# pka_id x y z label   (Angstrom)\n")
        f.write(f"{pka + 1} {p[0]:.3f} {p[1]:.3f} {p[2]:.3f} {name}\n")
    with open(out / "setup.in", "w") as f:                       # LAMMPS groups
        f.write(f"# generated by build_strand.py ({info})\n")
        f.write(f'variable far atom "sqrt((x-{p[0]:.3f})^2+(y-{p[1]:.3f})^2+(z-{p[2]:.3f})^2) > {RFREE}"\n')
        f.write("group border variable far\ngroup inner subtract all border\n")  # thermostat far away, free near the hit
        f.write("group keep type 1\n")                           # save every atom
        f.write(f"group pka1 id {pka + 1}\nvariable npka equal 1\n")  # the atom that gets kicked
    print(f"{info}, {len(pos):,} atoms")


if __name__ == "__main__":
    main()
