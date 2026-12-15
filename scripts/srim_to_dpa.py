"""
srim_to_dpa.py — turn SRIM "Quick Kinchin-Pease" output into real numbers.

What it does
------------
1. Reads SRIM output files from one run folder (e.g. data/He_10keV_Ed90/):
     E2RECOIL.txt  energy given to target atoms        [eV / (Angstrom * ion)]
     IONIZ.txt     energy lost to electrons            [eV / (Angstrom * ion)]
     VACANCY.txt   SRIM's own vacancy count            [vacancies / (Angstrom * ion)]
     RANGE.txt     where the implanted ions stopped    [(atoms/cm^3) / (atoms/cm^2)]
2. Computes the damage energy at every depth (Stoller et al. 2013 + 2019 erratum,
   Agarwal et al. 2021 practice):
       T_dam(x) = energy absorbed by target atoms(x) - ionization by recoils(x)
3. Converts it to NRT displacements with each layer's own E_d:
       nu_NRT(x) = 0.8 * T_dam(x) / (2 * E_d)
4. Converts per-ion numbers to dpa and implanted-ion concentration (appm) for a
   chosen fluence, then plots NRT dpa vs. SRIM's VACANCY dpa and the ion profile.

SRIM settings this assumes: Quick K-P mode, lattice binding energy = 0 eV,
E_d from ASTM E521 (W 90 eV, Cu 30 eV). Report all of this in your README.

Usage
-----
    python scripts/srim_to_dpa.py

Edit the CONFIG section first. Outputs go to figures/ and data/<run>/derived.csv.
"""

from pathlib import Path
import csv
import matplotlib.pyplot as plt

# =============================== CONFIG =====================================
RUN_DIR = Path("data/He_10keV_Ed90")   # folder holding the SRIM .txt files
FLUENCE = 1e16                          # ions per cm^2 (pick what your lab uses)
ION_NAME = "He"                         # just for labels

# Layers from the surface inward, matching your SRIM target exactly.
#   thickness_A : layer thickness in Angstrom
#   Ed_eV       : displacement threshold for NRT (ASTM E521)
#   n_atoms_cm3 : atomic number density of the layer (atoms / cm^3)
# CHECK the W number by hand: density 19.25 g/cm^3, molar mass 183.84 g/mol.
LAYERS = [
    {"name": "W", "thickness_A": 1200, "Ed_eV": 90.0, "n_atoms_cm3": 6.31e22},
    # Laminate example (uncomment and match your SRIM layers):
    # {"name": "W",  "thickness_A": 200, "Ed_eV": 90.0, "n_atoms_cm3": 6.31e22},
    # {"name": "Cu", "thickness_A": 50,  "Ed_eV": 30.0, "n_atoms_cm3": 8.49e22},
    # {"name": "W",  "thickness_A": 200, "Ed_eV": 90.0, "n_atoms_cm3": 6.31e22},
]
# ============================================================================

ANG_PER_CM = 1e8


def read_srim_table(path):
    """Return the numeric rows of a SRIM .txt file as lists of floats.

    SRIM files have a long text header, then rows like
        100001.E-04  1.2345E-03  0.0000E+00
    We keep any line whose every token parses as a number.
    """
    rows = []
    for line in Path(path).read_text(errors="ignore").splitlines():
        parts = line.split()
        if len(parts) < 2:
            continue
        try:
            rows.append([float(p) for p in parts])
        except ValueError:
            continue
    if not rows:
        raise ValueError(f"No numeric data found in {path}")
    return rows


def layer_at(depth_A):
    """Return the LAYERS entry that contains this depth."""
    top = 0.0
    for layer in LAYERS:
        if depth_A < top + layer["thickness_A"]:
            return layer
        top += layer["thickness_A"]
    return LAYERS[-1]


def main():
    e2r = read_srim_table(RUN_DIR / "E2RECOIL.txt")
    ion = read_srim_table(RUN_DIR / "IONIZ.txt")
    vac = read_srim_table(RUN_DIR / "VACANCY.txt")
    rng = read_srim_table(RUN_DIR / "RANGE.txt")

    n = min(len(e2r), len(ion), len(vac), len(rng))
    if len({len(e2r), len(ion), len(vac), len(rng)}) > 1:
        print("Warning: files have different numbers of rows; using the first", n)

    depth = [r[0] for r in e2r[:n]]
    bin_A = depth[1] - depth[0]  # SRIM uses 100 equal depth bins

    out = []
    for i in range(n):
        d = depth[i]
        layer = layer_at(d)
        # E2RECOIL: col 1 = energy from ions, cols 2.. = absorbed by each target element
        absorbed = sum(e2r[i][2:])
        # IONIZ: col 1 = by ions, col 2 = by recoils
        ioniz_recoils = ion[i][2]
        t_dam = max(absorbed - ioniz_recoils, 0.0)              # eV / (A * ion)
        nu_nrt = 0.8 * t_dam / (2.0 * layer["Ed_eV"])           # displacements / (A * ion)
        vac_srim = sum(vac[i][1:])                               # vacancies / (A * ion)

        # per (A * ion) -> per (cm * ion), times fluence (ion/cm^2) -> per cm^3, / N -> dpa
        to_dpa = ANG_PER_CM * FLUENCE / layer["n_atoms_cm3"]
        dpa_nrt = nu_nrt * to_dpa
        dpa_vac = vac_srim * to_dpa
        # RANGE col 1: implanted ions in (atoms/cm^3)/(atoms/cm^2); x fluence -> atoms/cm^3
        appm = rng[i][1] * FLUENCE / layer["n_atoms_cm3"] * 1e6

        out.append({"depth_A": d, "layer": layer["name"], "T_dam_eV_per_A_ion": t_dam,
                    "nu_NRT_per_A_ion": nu_nrt, "dpa_NRT": dpa_nrt,
                    "dpa_VACANCY": dpa_vac, f"{ION_NAME}_appm": appm})

    # ---- sanity checks you should look at every run ----
    tdam_total = sum(r["T_dam_eV_per_A_ion"] for r in out) * bin_A
    nrt_total = sum(r["nu_NRT_per_A_ion"] for r in out) * bin_A
    vac_total = sum(sum(v[1:]) for v in vac[:n]) * bin_A
    ion_ioniz_total = sum(r[1] for r in ion[:n]) * bin_A
    print(f"Damage energy per ion:        {tdam_total:10.1f} eV")
    print(f"Ionization by the ion itself: {ion_ioniz_total:10.1f} eV")
    print(f"NRT displacements per ion:    {nrt_total:10.2f}")
    print(f"SRIM VACANCY.txt per ion:     {vac_total:10.2f}")
    print(f"Peak NRT dpa at {FLUENCE:.1e} {ION_NAME}/cm^2: "
          f"{max(r['dpa_NRT'] for r in out):.3g}")
    print(f"Peak {ION_NAME} concentration: {max(r[f'{ION_NAME}_appm'] for r in out):.3g} appm")

    # ---- save table ----
    csv_path = RUN_DIR / "derived.csv"
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print("Wrote", csv_path)

    # ---- plot ----
    fig, ax1 = plt.subplots(figsize=(7, 4.2))
    x_nm = [r["depth_A"] / 10 for r in out]
    ax1.plot(x_nm, [r["dpa_NRT"] for r in out], color="#185FA5", lw=2,
             label="NRT dpa (damage energy method)")
    ax1.plot(x_nm, [r["dpa_VACANCY"] for r in out], color="#185FA5", lw=1.2,
             ls="--", label="SRIM VACANCY.txt (for comparison)")
    ax1.set_xlabel("Depth (nm)")
    ax1.set_ylabel(f"dpa at {FLUENCE:.0e} {ION_NAME}/cm²")

    ax2 = ax1.twinx()
    ax2.plot(x_nm, [r[f"{ION_NAME}_appm"] for r in out], color="#BA7517", lw=1.8,
             label=f"Implanted {ION_NAME} (appm)")
    ax2.set_ylabel(f"{ION_NAME} concentration (appm)", color="#854F0B")

    # shade every other layer so interfaces are visible
    top = 0.0
    for k, layer in enumerate(LAYERS):
        if len(LAYERS) > 1 and k % 2 == 1:
            ax1.axvspan(top / 10, (top + layer["thickness_A"]) / 10, color="0.9", zorder=0)
        top += layer["thickness_A"]

    lines = ax1.get_lines() + ax2.get_lines()
    ax1.legend(lines, [l.get_label() for l in lines], frameon=False, fontsize=9, loc="upper right")
    ax1.set_title(f"{RUN_DIR.name}: damage and {ION_NAME} vs. depth")
    fig.tight_layout()
    fig_path = Path("figures") / f"{RUN_DIR.name}_dpa.png"
    fig_path.parent.mkdir(exist_ok=True)
    fig.savefig(fig_path, dpi=200)
    print("Wrote", fig_path)


if __name__ == "__main__":
    main()
