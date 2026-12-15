"""
combine_runs.py: combine two SRIM runs into one "dual-beam" irradiation.

Idea
----
SRIM can only fire one ion type per run, so we ran:
  1. He into W   -> gives implanted He (appm) and a little damage
  2. W into W    -> self-ion damage that stands in for neutron damage
Each run's output is "per ion", so we can scale each one by its own fluence
and add the damage together at every depth:

    dpa_total(x) = dpa_He(x) + dpa_W(x)
    He_appm(x)   = from the He run's RANGE.txt
    ratio(x)     = He_appm(x) / dpa_total(x)      [appm He per dpa]

Damage uses the NRT damage-energy method (Stoller et al. 2013):
    T_dam = E2RECOIL absorbed by target - IONIZ by recoils
    nu    = 0.8 * T_dam / (2 * E_d)

LIMITATION (put this in the README): this is just addition. SRIM has no
memory and no physics of He interacting with defects (He trapping in
vacancies, bubble formation, synergy between beams). The combined profile
tells you WHERE He and damage overlap and in what ratio, not what the
microstructure would do.

Usage:  python scripts/combine_runs.py
"""

from pathlib import Path
import csv
import matplotlib.pyplot as plt

# =============================== CONFIG =====================================
HE_RUN = Path("data/He_10keV_Ed90")
HE_FLUENCE = 3.7e11        # He / cm^2   (~1 appm He at the He peak)

W_RUN = Path("data/W_600keV_Ed90")
W_FLUENCE = 1.7e14         # W / cm^2    (~1 dpa at the W damage peak)

ED_EV = 90.0               # W displacement threshold (ASTM E521)
N_W = 6.31e22              # W atoms / cm^3 (19.25 g/cm^3)

# Only show the He/dpa ratio where damage is at least this fraction of its peak.
# Deep in the sample dpa -> 0, so the ratio blows up and means nothing there.
RATIO_CUTOFF = 0.05

OUT_NAME = "dualbeam_He_W"
# ============================================================================

ANG_PER_CM = 1e8


def read_srim_table(path):
    """Numeric rows of a SRIM .txt file (skips the text header)."""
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


def load_run(run_dir, fluence):
    """Return depth (A), NRT dpa, and implanted-ion appm for one run at a fluence."""
    e2r = read_srim_table(run_dir / "E2RECOIL.txt")
    ion = read_srim_table(run_dir / "IONIZ.txt")
    rng = read_srim_table(run_dir / "RANGE.txt")
    n = min(len(e2r), len(ion), len(rng))

    depth, dpa, appm = [], [], []
    for i in range(n):
        t_dam = max(sum(e2r[i][2:]) - ion[i][2], 0.0)     # eV / (A * ion)
        nu = 0.8 * t_dam / (2.0 * ED_EV)                   # displacements / (A * ion)
        depth.append(e2r[i][0])
        dpa.append(nu * ANG_PER_CM * fluence / N_W)
        appm.append(rng[i][1] * fluence / N_W * 1e6)
    return depth, dpa, appm


def main():
    d_he, dpa_he, he_appm = load_run(HE_RUN, HE_FLUENCE)
    d_w, dpa_w, _ = load_run(W_RUN, W_FLUENCE)   # implanted W is just W: ignore it

    # Both runs must use the same target depth (1200 A -> same 100 bins).
    n = min(len(d_he), len(d_w))
    if abs(d_he[1] - d_he[0] - (d_w[1] - d_w[0])) > 1e-6:
        raise ValueError("The two runs have different depth bins. Use the same "
                         "target thickness in both SRIM runs.")

    depth = d_he[:n]
    dpa_tot = [dpa_he[i] + dpa_w[i] for i in range(n)]
    peak_dpa = max(dpa_tot)
    ratio = [he_appm[i] / dpa_tot[i] if dpa_tot[i] > RATIO_CUTOFF * peak_dpa else None
             for i in range(n)]

    # ---- summary ----
    i_he = max(range(n), key=lambda i: he_appm[i])
    print(f"He fluence {HE_FLUENCE:.2e} /cm^2,  W fluence {W_FLUENCE:.2e} /cm^2")
    print(f"Peak total dpa:            {peak_dpa:.3g}")
    print(f"Share of damage from He:   {sum(dpa_he[:n]) / sum(dpa_tot):.1%}")
    print(f"Peak He:                   {he_appm[i_he]:.3g} appm at {depth[i_he]/10:.1f} nm")
    print(f"dpa at the He peak:        {dpa_tot[i_he]:.3g}")
    print(f"He/dpa at the He peak:     {he_appm[i_he] / dpa_tot[i_he]:.3g} appm/dpa")

    # ---- save table ----
    csv_path = Path("data") / f"{OUT_NAME}.csv"
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["depth_A", "dpa_from_He", "dpa_from_W", "dpa_total",
                    "He_appm", "He_appm_per_dpa"])
        for i in range(n):
            w.writerow([depth[i], dpa_he[i], dpa_w[i], dpa_tot[i], he_appm[i],
                        "" if ratio[i] is None else ratio[i]])
    print("Wrote", csv_path)

    # ---- plot: top = dpa + He, bottom = He/dpa ratio ----
    x = [d / 10 for d in depth]
    fig, (ax1, ax3) = plt.subplots(2, 1, figsize=(7, 6.5), sharex=True,
                                   gridspec_kw={"height_ratios": [2, 1]})

    ax1.plot(x, dpa_tot, color="#185FA5", lw=2.2, label="Total dpa (NRT)")
    ax1.plot(x, dpa_w, color="#185FA5", lw=1.2, ls="--", label="dpa from W ions")
    ax1.plot(x, dpa_he, color="#185FA5", lw=1.2, ls=":", label="dpa from He ions")
    ax1.set_ylabel("dpa")

    ax2 = ax1.twinx()
    ax2.plot(x, he_appm, color="#BA7517", lw=1.8, label="He (appm)")
    ax2.set_ylabel("He concentration (appm)", color="#854F0B")
    lines = ax1.get_lines() + ax2.get_lines()
    ax1.legend(lines, [l.get_label() for l in lines], frameon=False, fontsize=9,
               loc="upper right")
    ax1.set_title(f"Dual-beam surrogate: {W_FLUENCE:.1e} W + {HE_FLUENCE:.1e} He per cm²")

    ax3.plot(x, [r if r is not None else float("nan") for r in ratio],
             color="#3B6D11", lw=2)
    ax3.set_ylabel("appm He / dpa")
    ax3.set_xlabel("Depth (nm)")

    fig.tight_layout()
    fig_path = Path("figures") / f"{OUT_NAME}.png"
    fig_path.parent.mkdir(exist_ok=True)
    fig.savefig(fig_path, dpi=200)
    print("Wrote", fig_path)


if __name__ == "__main__":
    main()
