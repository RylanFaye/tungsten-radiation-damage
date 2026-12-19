"""
count_defects.py: Wigner-Seitz defect count for every LAMMPS cascade run.

For each run folder that has ref.dump (before the PKA) and final.dump (after),
OVITO compares the two: an empty reference site = vacancy, an extra atom on a
site = interstitial. Same analysis as clicking through the OVITO GUI, but for
all runs at once.

Note: Wigner-Seitz always gives equal totals (N atoms, N sites). In a wire, an
interstitial that reaches the surface becomes an adatom sitting on a surface
site, so it still counts. That's why wire defects are split into "core" (inside
the metal) and "surface" (within SURFACE_SHELL of the surface).

Run from the repo root:   python scripts/count_defects.py
Writes:                    data/md_defect_counts.csv
"""

from pathlib import Path
import csv
import statistics

import numpy as np

from ovito.io import import_file
from ovito.modifiers import WignerSeitzAnalysisModifier, CoordinationAnalysisModifier
from ovito.pipeline import FileSource

LAMMPS_DIR = Path("lammps")
OUT_CSV = Path("data/md_defect_counts.csv")

# NRT for a 2 keV PKA with no electronic stopping in MD (T_dam = full 2000 eV)
NRT = 0.8 * 2000 / (2 * 90)

# Defects closer than this to a wire or pore surface count as "surface", not "core" (Angstrom)
SURFACE_SHELL = 5.0


def count(run_dir, kind):
    pipeline = import_file(str(run_dir / "final.dump"))
    ws = WignerSeitzAnalysisModifier()
    ws.reference = FileSource()
    ws.reference.load(str(run_dir / "ref.dump"))
    pipeline.modifiers.append(ws)
    if kind == "lattice":
        # 14 neighbors (1st + 2nd shells at 2.74 and 3.17 A) inside 3.8 A; the 3rd
        # shell is at 4.48 A, so thermal vibration cannot change the count
        pipeline.modifiers.append(CoordinationAnalysisModifier(cutoff=3.8))
    data = pipeline.compute()
    occ = np.asarray(data.particles["Occupancy"])        # one value per reference site
    pos = np.asarray(data.particles.positions)

    # Distance of each site from the wire's surface. For bulk (no surface) every
    # site counts as "core". In a wire, defects within SURFACE_SHELL of the
    # surface are surface adatoms / surface vacancies, not defects inside the metal.
    cell = data.cell
    center = np.array([cell[i, 3] + cell[i, i] / 2 for i in range(3)])
    if kind == "wire":
        r = np.hypot(pos[:, 0] - center[0], pos[:, 1] - center[1])
        core = r < r.max() - SURFACE_SHELL
    elif kind == "lattice":
        # complex shape: find surface sites by low coordination, then mark every
        # site within SURFACE_SHELL of one
        from ovito.data import CutoffNeighborFinder
        coord = np.asarray(data.particles["Coordination"])
        surf = np.zeros(len(occ), bool)
        finder = CutoffNeighborFinder(SURFACE_SHELL, data)
        for i in np.where(coord < 14)[0]:
            surf[i] = True
            for nb in finder.find(i):
                surf[nb.index] = True
        core = ~surf
    elif kind == "pores":
        # pore sits at the box center: sites closest to it are the pore surface
        r = np.linalg.norm(pos - center, axis=1)
        core = r > r.min() + SURFACE_SHELL
    else:
        core = np.ones(len(occ), bool)

    vac = occ == 0
    extra = np.clip(occ - 1, 0, None)                   # extra atoms on a site
    return {"vac_core": int(vac[core].sum()), "int_core": int(extra[core].sum()),
            "vac_surface": int(vac[~core].sum()), "int_surface": int(extra[~core].sum()),
            "atoms": int(data.particles.count)}


def label(run_dir):
    parts = run_dir.relative_to(LAMMPS_DIR).parts
    if parts[0] == "02_cascade":
        seed = parts[1].replace("seed", "") if len(parts) > 1 else "1"
        return "bulk", seed
    if parts[0] == "03_nanowire":
        return f"wire {parts[1].replace('D', 'D=').replace('nm', ' nm')}", "1"
    if parts[0] == "05_lattice":
        energy, site, seed = parts[1].split("_")        # e.g. 2keV_A_seed1
        return f"lattice {site} {energy}", seed.replace("seed", "")
    if parts[0] == "06_bulk10keV":
        return "bulk 10keV", parts[1].replace("seed", "")
    if parts[0] == "04_pores":
        seed = parts[1].replace("seed", "") if len(parts) > 1 else "1"
        return "pores", seed
    return parts[0], "?"


def main():
    # multi-cascade runs (with points.txt) are handled by analyze_multi.py
    runs = sorted(p.parent for p in LAMMPS_DIR.rglob("final.dump")
                  if (p.parent / "ref.dump").exists() and not (p.parent / "points.txt").exists())
    rows = []
    print(f"{'system':<18}{'seed':>5}{'atoms':>8}{'vac_core':>10}{'int_core':>10}"
          f"{'vac_surf':>10}{'int_surf':>10}")
    for run in runs:
        system, seed = label(run)
        c = count(run, system.split()[0])
        rows.append({"system": system, "seed": seed, "folder": str(run), **c})
        print(f"{system:<18}{seed:>5}{c['atoms']:>8}{c['vac_core']:>10}{c['int_core']:>10}"
              f"{c['vac_surface']:>10}{c['int_surface']:>10}")

    print()
    for system in dict.fromkeys(r["system"] for r in rows):
        sel = [r for r in rows if r["system"] == system]
        if len(sel) > 1:
            for key in ("vac_core", "int_core"):
                vals = [r[key] for r in sel]
                print(f"{system:<18} {key}: {statistics.mean(vals):.1f} +/- "
                      f"{statistics.stdev(vals):.1f} over {len(vals)} seeds")
    print(f"(NRT: 2 keV = {NRT:.1f}, 10 keV = {NRT * 5:.1f} Frenkel pairs)")

    OUT_CSV.parent.mkdir(exist_ok=True)
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("Wrote", OUT_CSV)


if __name__ == "__main__":
    main()
