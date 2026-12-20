"""
build_structure.py: build a nanoporous W structure + several cascade start points.

  sponge : random bicontinuous nanoporous W (leveled-wave method). A sum of random
           plane waves with one wavelength is thresholded at 50%, giving connected
           ligaments and nodes like real dealloyed nanoporous metals. Waves are
           chosen to fit the box, so the structure is periodic.
  struts : the strut lattice (x, y, z cylinders crossing at a node), any size.

Writes into the output folder:
  data.W      LAMMPS data file (bcc W atoms)
  points.txt  cascade start points: id x y z label
  setup.in    LAMMPS commands for the thermostat/keep groups and the PKA groups

Usage:
  python build_structure.py sponge --L 50 --lam 16 --seed 3 --out <folder>
  python build_structure.py sponge --L 40 --lam 16 --ncascades 4 --pick random --out <folder>
  python build_structure.py struts --L 40 --Rs 10 --out <folder>
"""
import argparse
from pathlib import Path
import numpy as np

A0 = 3.1648          # W lattice constant (A), matches the perfect-crystal check
RHO = 2 / A0**3      # atoms per A^3


def bcc_positions(n):
    g = np.arange(n) * A0
    X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
    corner = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
    return np.concatenate([corner, corner + A0 / 2])


def sponge(pos, L, lam, seed):
    rng = np.random.default_rng(seed)
    m = L / lam
    R = int(np.ceil(m)) + 1
    waves = [(a, b, c) for a in range(-R, R + 1) for b in range(-R, R + 1) for c in range(-R, R + 1)
             if abs(np.sqrt(a * a + b * b + c * c) - m) < 0.5 and (a, b, c) > (0, 0, 0)]
    f = np.zeros(len(pos))
    k = 2 * np.pi / L
    for (a, b, c) in waves:
        f += np.cos(k * (a * pos[:, 0] + b * pos[:, 1] + c * pos[:, 2]) + rng.uniform(0, 2 * np.pi))
    keep = f > np.median(f)          # 50% porosity
    return keep, f, len(waves)


def struts(pos, L, Rs):
    c = L / 2
    r2 = Rs * Rs
    inx = (pos[:, 1] - c) ** 2 + (pos[:, 2] - c) ** 2 < r2
    iny = (pos[:, 0] - c) ** 2 + (pos[:, 2] - c) ** 2 < r2
    inz = (pos[:, 0] - c) ** 2 + (pos[:, 1] - c) ** 2 < r2
    return inx | iny | inz


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["sponge", "struts"])
    ap.add_argument("--L", type=float, required=True, help="box size, nm")
    ap.add_argument("--lam", type=float, default=16.0, help="sponge wavelength, nm")
    ap.add_argument("--Rs", type=float, default=10.0, help="strut radius, nm")
    ap.add_argument("--seed", type=int, default=3, help="sponge geometry seed")
    ap.add_argument("--rfree", type=float, default=7.0, help="no thermostat within this of a PKA, nm")
    ap.add_argument("--rkeep", type=float, default=14.0, help="save atoms within this of a PKA, nm")
    ap.add_argument("--ncascades", type=int, default=8,
                    help="sponge: number of cascade sites (4 = tetrahedral subset of the 2x2x2 grid)")
    ap.add_argument("--pick", choices=["deep", "random"], default="deep",
                    help="sponge: start each cascade at the deepest atom near the site, or a random one")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    n = int(round(a.L * 10 / A0))
    Lb = n * A0                                   # box length in A
    pos = bcc_positions(n)

    if a.kind == "sponge":
        keep, f, nw = sponge(pos, Lb, a.lam * 10, a.seed)
        pos, f = pos[keep], f[keep]
        # 2 x 2 x 2 grid of cascade sites, 1/2 box apart (or a tetrahedral subset of
        # 4). At each, start at the atom deepest inside the metal within 5 nm
        # (highest field value), or at a random atom within 5 nm (--pick random,
        # which samples cascades anywhere in the metal, surfaces included).
        rng = np.random.default_rng(a.seed + 100)
        grid = [(gx, gy, gz) for gx in (0.25, 0.75) for gy in (0.25, 0.75) for gz in (0.25, 0.75)]
        if a.ncascades == 4:
            grid = [g for g in grid if sum(x > 0.5 for x in g) % 2 == 0]
        grid = grid[:a.ncascades]
        pts, labels = [], []
        for gxyz in grid:
            g = np.array(gxyz) * Lb
            d = np.linalg.norm(pos - g, axis=1)
            near = np.where(d < 50)[0]
            i = near[np.argmax(f[near])] if a.pick == "deep" else rng.choice(near)
            pts.append(int(i)); labels.append("sponge")
        info = f"sponge: {nw} waves, wavelength {a.lam} nm, 50% porosity"
    else:
        keep = struts(pos, Lb, a.Rs * 10)
        pos = pos[keep]
        # shift by L/4 so the node and three strut middles all sit inside the box
        pos = (pos + Lb / 4) % Lb
        q, h = Lb / 4, 3 * Lb / 4
        targets = {"node": (h, h, h), "strut_x": (q, h, h), "strut_y": (h, q, h), "strut_z": (h, h, q)}
        pts, labels = [], []
        for lab, t in targets.items():
            pts.append(int(np.argmin(np.linalg.norm(pos - np.array(t), axis=1)))); labels.append(lab)
        info = f"struts: radius {a.Rs} nm, node spacing {a.L} nm, porosity {1 - len(pos) / (2 * n**3):.0%}"

    ids = np.arange(1, len(pos) + 1)
    with open(out / "data.W", "w") as fh:
        fh.write(f"# {info}\n\n{len(pos)} atoms\n1 atom types\n\n")
        fh.write(f"0 {Lb:.6f} xlo xhi\n0 {Lb:.6f} ylo yhi\n0 {Lb:.6f} zlo zhi\n\nMasses\n\n1 183.84\n\nAtoms # atomic\n\n")
        np.savetxt(fh, np.column_stack([ids, np.ones(len(pos)), pos]), fmt="%d %d %.4f %.4f %.4f")

    P = pos[pts]
    with open(out / "points.txt", "w") as fh:
        fh.write("# pka_id x y z label   (Angstrom)\n")
        for i, p, lab in zip(pts, P, labels):
            fh.write(f"{i + 1} {p[0]:.3f} {p[1]:.3f} {p[2]:.3f} {lab}\n")

    def dist(p):
        return f"sqrt((x-{p[0]:.3f})^2+(y-{p[1]:.3f})^2+(z-{p[2]:.3f})^2)"
    rf, rk = a.rfree * 10, a.rkeep * 10
    with open(out / "setup.in", "w") as fh:
        fh.write(f"# generated by build_structure.py ({info})\n")
        fh.write('variable far atom "' + " && ".join(f"{dist(p)} > {rf}" for p in P) + '"\n')
        fh.write('variable near atom "' + " || ".join(f"{dist(p)} < {rk}" for p in P) + '"\n')
        fh.write("group border variable far\ngroup inner subtract all border\ngroup keep variable near\n")
        for k, i in enumerate(pts, 1):
            fh.write(f"group pka{k} id {i + 1}\n")
        fh.write(f"variable npka equal {len(pts)}\n")

    print(info)
    print(f"box {Lb / 10:.2f} nm, atoms {len(pos):,}, cascades {len(pts)}")


if __name__ == "__main__":
    main()
