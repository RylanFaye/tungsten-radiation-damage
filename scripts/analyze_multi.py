"""
analyze_multi.py: defect count for each cascade in the multi-cascade runs
(lammps/07_thick_struts/*, lammps/08_sponge/*), plus a plot of surviving defects
vs. how far the cascade started from a free surface.

For every run folder with points.txt, ref.dump and final.dump:
  - Wigner-Seitz analysis (OVITO): occupancy 0 = vacancy, 2+ = interstitial
  - surface sites = fewer than 14 neighbors within 3.8 A (1st + 2nd shells at
    2.74 and 3.17 A; the 3rd shell is at 4.48 A, so the 3.8 A cutoff is far from
    every shell and thermal vibration cannot change the count); "surface" defects are
    within 5 A of one, "core" defects are inside the metal
  - each cascade gets the defects within R_COUNT of its start point
  - depth = distance from the start point to the nearest surface

Run from the repo root:  python scripts/analyze_multi.py
Writes: data/md_multi_cascades.csv, figures/defects_vs_depth.png
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
from ovito.io import import_file
from ovito.pipeline import FileSource
from ovito.modifiers import (WignerSeitzAnalysisModifier, CoordinationAnalysisModifier,
                             ExpressionSelectionModifier, ExpandSelectionModifier)

R_COUNT = 80.0        # A: defects within this distance of a start point belong to that cascade
SHELL = 5.0           # A: surface shell thickness
DEPTH_MAX = 130.0     # A: look this far for the nearest surface (saved region is 140 A)
OUT_CSV = Path("data/md_multi_cascades.csv")
OUT_FIG = Path("figures/defects_vs_depth.png")


def analyze(run):
    pts = [l.split() for l in open(run / "points.txt") if not l.startswith("#")]
    P = np.array([[float(v) for v in p[1:4]] for p in pts])
    labels = [p[4] for p in pts]

    pipe = import_file(str(run / "final.dump"))
    ws = WignerSeitzAnalysisModifier()
    ws.reference = FileSource()
    ws.reference.load(str(run / "ref.dump"))
    pipe.modifiers.append(ws)                                        # sites = reference positions
    pipe.modifiers.append(CoordinationAnalysisModifier(cutoff=3.8))  # bcc: 14 neighbors (1st+2nd shells)
    pipe.modifiers.append(ExpressionSelectionModifier(expression="Coordination < 14"))
    surf_raw = None
    data0 = pipe.compute()
    surf_raw = np.asarray(data0.particles.selection).astype(bool)    # the surface itself
    pipe.modifiers.append(ExpandSelectionModifier(mode=ExpandSelectionModifier.ExpansionMode.Cutoff,
                                                  cutoff=SHELL))
    data = pipe.compute()
    occ = np.asarray(data.particles["Occupancy"])
    pos = np.asarray(data.particles.positions)
    shell = np.asarray(data.particles.selection).astype(bool)
    L = np.array([data.cell[i, i] for i in range(3)])

    vac = occ == 0
    extra = np.clip(occ - 1, 0, None)
    rows = []
    for k, (p, lab) in enumerate(zip(P, labels), 1):
        d = pos - p
        d -= L * np.round(d / L)                     # periodic minimum image
        r = np.linalg.norm(d, axis=1)
        mine = r < R_COUNT
        # nearest real surface (ignore the edge of the saved region, which is farther out)
        s = surf_raw & (r < DEPTH_MAX)
        depth = r[s].min() / 10 if s.any() else float("nan")
        core, surf = mine & ~shell, mine & shell
        rows.append({"run": str(run), "cascade": k, "site": lab, "depth_nm": round(depth, 2),
                     "vac_core": int(vac[core].sum()), "int_core": int(extra[core].sum()),
                     "vac_surface": int(vac[surf].sum()), "int_surface": int(extra[surf].sum())})
    return rows


def main():
    runs = sorted(p.parent for p in Path("lammps").rglob("points.txt")
                  if (p.parent / "final.dump").exists())
    rows = []
    print(f"{'run':<34}{'#':>3} {'site':<9}{'depth nm':>9}{'vac_core':>9}{'int_core':>9}{'vac_surf':>9}{'int_surf':>9}")
    for run in runs:
        for r in analyze(run):
            rows.append(r)
            print(f"{str(run)[7:]:<34}{r['cascade']:>3} {r['site']:<9}{r['depth_nm']:>9}"
                  f"{r['vac_core']:>9}{r['int_core']:>9}{r['vac_surface']:>9}{r['int_surface']:>9}")

    print()
    groups = {}
    for r in rows:
        key = (str(Path(r["run"]).parent.name), "node" if r["site"] == "node" else
               "strut" if r["site"].startswith("strut") else r["site"])
        groups.setdefault(key, []).append(r)
    for (folder, site), g in groups.items():
        v = [x["vac_core"] for x in g]; i = [x["int_core"] for x in g]
        sv = [x["vac_surface"] for x in g]
        print(f"{folder:<16}{site:<8} n={len(g)}  core vac {np.mean(v):.1f} +/- {np.std(v):.1f}   "
              f"core int {np.mean(i):.1f} +/- {np.std(i):.1f}   surface vac {np.mean(sv):.1f}")
    print("(10 keV bulk baseline, 6 seeds: 9.0 core vacancies and 9.0 core interstitials)")

    OUT_CSV.parent.mkdir(exist_ok=True)
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("Wrote", OUT_CSV)

    # surviving defects inside the metal vs. depth of the start point
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    styles = {"node": ("#534AB7", "s", "Lattice node"), "strut": ("#0F6E56", "^", "Lattice strut"),
              "sponge": ("#D85A30", "o", "Random sponge")}
    for key, (col, mk, name) in styles.items():
        g = [r for r in rows if (r["site"].startswith(key) if key != "sponge" else r["site"] == "sponge")]
        if g:
            ax.scatter([r["depth_nm"] for r in g], [r["vac_core"] + r["int_core"] for r in g],
                       c=col, marker=mk, s=45, label=name, edgecolors="none")
    ax.axhline(18, color="#5E5E5E", ls="--", lw=1)
    ax.text(ax.get_xlim()[1], 18.4, "10 keV bulk (9.0 vac + 9.0 int)", ha="right", va="bottom",
            fontsize=9, color="#5E5E5E")
    ax.set_xlabel("Distance from cascade start to nearest surface (nm)")
    ax.set_ylabel("Defects left inside the metal\n(core vacancies + interstitials)")
    ax.set_title("10 keV cascades in nanoporous W")
    ax.legend(frameon=False, fontsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    OUT_FIG.parent.mkdir(exist_ok=True)
    fig.savefig(OUT_FIG, dpi=200)
    print("Wrote", OUT_FIG)


if __name__ == "__main__":
    main()
