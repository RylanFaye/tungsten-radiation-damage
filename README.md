# Radiation damage in tungsten: SRIM, molecular dynamics, and kinetic Monte Carlo

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25610292.svg)](https://doi.org/10.5281/zenodo.25610292)

Simulations of radiation damage in tungsten, the leading plasma-facing material
for fusion reactors, in three parts:

1. **SRIM + NRT dpa.** 10 keV He and 600 keV W self-ions in W. Python scripts turn
   raw SRIM output into displacement damage (NRT dpa) with the damage-energy method
   recommended by Stoller et al. (2013), then combine the two runs into a dual-beam
   (He + W) surrogate for fusion damage with helium.
2. **LAMMPS molecular dynamics.** 2 and 10 keV collision cascades in bulk W, W
   nanowires, W next to a nanopore, and nanoporous W networks with 10 nm and
   20 nm ligaments, to test whether free surfaces (as in nanoporous W) reduce
   the damage that survives.
3. **Kinetic Monte Carlo.** Takes the defects left at the end of each MD run and
   follows them for up to 1 second at 300-1000 K, to see what free surfaces do
   once vacancies can move.

**Main result:** nanoporous W is worse than bulk at low temperature and better
at high temperature, and where the switch happens depends on how strongly
vacancies cluster. Right after a cascade (MD), free surfaces pull interstitials out
of the metal and strand the vacancies, so a 10 nm ligament keeps ~76 vacancies per
10 keV cascade versus ~9 in bulk. Under continuous irradiation (KMC), those
vacancies pile up 5-10x faster than in bulk at 600-700 K, but above a crossover
temperature of **~750 K** they reach the nearby surfaces and the network ends up
with far fewer vacancies than bulk. If vacancies bind into clusters, they get
stuck before reaching a surface and the crossover moves up to **~960 K**. A realistic random nanoporous structure
with ~10 nm ligaments behaved like the idealized strut lattice: about half of
10 keV cascades tore up a ligament surface. 20 nm ligaments survive them with
bulk-like damage.

![When nanoporous W beats bulk W](figures/kmc_crossover.png)

![KMC summary](figures/kmc_summary.png)

![10 keV cascade in a 10 nm nanoporous W ligament](figures/lattice_strut_10keV_seed2_cascade.gif)

Self-directed winter break 2026 project by Rylan Faye (Nuclear Engineering,
University of Tennessee, Knoxville).

## Repository layout

```
data/        raw SRIM output per run (+ derived.csv), md_defect_counts.csv, md_multi_cascades.csv, kmc_results.csv
scripts/     srim_to_dpa.py    - one SRIM run -> NRT dpa and ion concentration vs. depth
             combine_runs.py   - He + W runs at separate fluences -> dpa, He, He/dpa
             count_defects.py  - Wigner-Seitz defect counts for every single-cascade LAMMPS run (OVITO)
             build_structure.py - builds large porous structures (strut lattice or random sponge)
             analyze_multi.py  - per-cascade defect counts and surface distance for multi-cascade runs
             kmc.py            - kinetic Monte Carlo of defects after each MD run (300-1000 K)
             kmc_accumulate.py - KMC damage build-up from many cascades at a fixed dose rate
             render_sponge.py  - renders the sponge as a see-through surface with its cascade defects
             plot_crossover.py - crossover plot from the KMC temperature scan
lammps/      01_perfect   - perfect-crystal check (in.perfect)
             02_cascade   - bulk cascades, seeds 1-5 (in.cascade)
             03_nanowire  - nanowire cascades, D = 4, 6, 10 nm (in.nanowire)
             04_pores     - cascades next to a 4 nm pore, seeds 1-3 (in.pores)
             05_lattice   - nanoporous strut lattice, 2 and 10 keV, strut vs node (in.lattice)
             06_bulk10keV - 10 keV bulk baseline, seeds 1-2
             07_thick_struts - 20 nm strut network, four 10 keV cascades per run (in.multi)
             08_sponge    - random nanoporous sponge, ~10 nm ligaments, four 10 keV cascades
             run_overnight.sh - runs all lattice + 10 keV bulk jobs in order
             run_multi.sh  - builds and runs the large multi-cascade structures on MPI
             run_overnight2.sh, run_overnight3.sh - extra bulk seeds, sponge, and KMC batches
             run_kmc_scan.sh - KMC temperature scan for the crossover (runs jobs in parallel)
figures/     plots, OVITO renders, and cascade animations
```

## How to reproduce

```
python -m venv .venv && source .venv/bin/activate
pip install matplotlib ovito
python scripts/srim_to_dpa.py      # edit RUN_DIR / ION_NAME / FLUENCE at the top
python scripts/combine_runs.py     # edit the two fluences at the top

cd lammps/02_cascade && lmp_serial -in in.cascade -var seed 1      # same for the others
cd ../.. && python scripts/count_defects.py

NP=8 bash lammps/run_multi.sh       # large structures (needs lmp_mpi + Homebrew open-mpi)
python scripts/analyze_multi.py
python scripts/kmc.py               # KMC on every MD run (~10 min)
python scripts/kmc_accumulate.py --eb 0 0.3   # damage build-up (~1 h)
NJ=8 bash lammps/run_kmc_scan.sh    # crossover scan, 72 runs in parallel (~6-8 h)
python scripts/plot_crossover.py
```

SRIM settings for both runs: target W, 1200 Å, 19.25 g/cm³; E_d = 90 eV
(ASTM E521), lattice binding 0 eV, surface binding 8.68 eV; Quick Kinchin-Pease
mode; 5000 ions each.

# Part 1: SRIM

## SRIM results

![He 10 keV into W](figures/He_10keV_Ed90_dpa.png)
![W 600 keV into W](figures/W_600keV_Ed90_dpa.png)


| Run | Damage energy / ion | NRT displacements / ion | SRIM VACANCY / ion |
|---|---|---|---|
| 10 keV He → W | 530 eV | 2.36 | 3.42 |
| 600 keV W → W | 390.7 keV | 1737 | 1742 |

All runs: SRIM Quick Kinchin-Pease, E_d = 90 eV, lattice binding = 0, W density 19.25 g/cm³.
NRT dpa is computed from damage energy (E2RECOIL − IONIZ), following Stoller et al. 2013.

### Why NRT and VACANCY.txt disagree for He but not W
SRIM's VACANCY.txt counts each recoil separately, and any recoil with 90–225 eV
counts as one full displacement. The damage-energy method applies the linear NRT
formula to the total, so a 100 eV recoil is worth only ~0.44 displacements.
He is much lighter than W (T_max ≈ 830 eV), so it makes mostly low-energy recoils near
threshold, and VACANCY.txt comes out ~45% higher. W → W has equal masses
(T_max = full ion energy), so most recoils are large cascades where both methods
agree (within 0.3%). The difference is a near-threshold effect: it matters for light
ions and disappears for heavy ions.

## Dual-beam surrogate (combined He + W runs)

SRIM fires one ion type per run, so the He and W self-ion runs were scaled by
separate fluences and added depth-by-depth (`scripts/combine_runs.py`):

- W 600 keV: 1.7e14 W/cm² → ~1 dpa at the damage peak
- He 10 keV: 3.7e11 He/cm² → ~1 appm He at the He peak

Results:
- Essentially all damage comes from the W beam; He contributes ~5e-6 dpa.
  The W beam makes the damage and the He beam delivers the gas.
![Dual-beam profiles](figures/dualbeam_He_W.png)

- The He/dpa ratio is not constant with depth: ~0.5 near the surface,
  ~1 appm/dpa in the **20–35 nm** band, and ~1.5 at 40–60 nm, because the damage
  falls off faster than the He. Results are only meaningful at a stated depth.
- Beyond ~60 nm both dpa and He are small, and the ratio is statistical noise.

Limitations: this is simple addition. SRIM has no memory between ions, no
He–defect interaction (trapping, bubble formation), no dose-rate effects,
and no beam synergy. The output shows where He and damage overlap and in
what ratio, not what the microstructure would do.

Statistics: rerunning W with 5000 ions instead of ~2000 changed NRT
displacements per ion by less than 0.01% (1736.6 both times); more ions
mainly smooth the depth profiles, since noise scales as 1/√N.

# Part 2: Molecular dynamics

## Setup

- LAMMPS, Zhou EAM W potential with ZBL added below 2.2 Å for close collisions
  (ZBL is the same screened-Coulomb repulsion SRIM uses)
- 2 keV primary knock-on atom (PKA) fired along [1 3 5], 300 K, followed for 15 ps,
  no electronic stopping
- Edge-thermostatted boxes; adaptive timestep during the cascade
- Defects counted by Wigner-Seitz analysis in OVITO (`scripts/count_defects.py`),
  split into "core" (inside the metal) and "surface" (within 0.5 nm of a free surface)
- Perfect-crystal check: a = 3.1648 Å (exp. 3.165), E_coh = −8.76 eV/atom (exp. −8.90)

## Results

| System | Seeds | Core vacancies | Core interstitials | Interstitials at surface | Total Frenkel pairs |
|---|---|---|---|---|---|
| Bulk W | 5 | 3.2 ± 1.3 | 3.2 ± 1.3 | 0 | 3.2 |
| W next to a 4 nm pore (PKA 1 nm from pore) | 3 | 6.7 ± 2.1 | 0.7 ± 0.6 | ~8.7 | ~9.3 |
| W nanowire D = 10 / 6 / 4 nm (preliminary) | 1 each | 3 / 4 / 8 | 3 / 2 / 0 | 1 / 7 / 20 | — |

NRT estimate for a 2 keV PKA (E_d = 90 eV): 0.8 × 2000 / (2 × 90) ≈ 8.9 Frenkel pairs.

| Bulk W | Next to a pore |
|---|---|
| ![Bulk defects](figures/bulk_2keV_defects_dark.png) | ![Pore defects](figures/pores_seed2_angle.png) |

Blue = vacancies, red = interstitials. In the pore runs, the pore sits at the box
center (not drawn) and the PKA starts just to one side of it.

## What the results mean

**Bulk: most damage heals.** At the ~0.2 ps peak, the cascade's heat spike displaces
far more atoms than survive. As it cools over the next few picoseconds, about
two-thirds of the displaced atoms fall back into nearby vacancies (recombination),
so only ~36% of the NRT estimate survives.

**Next to a pore: recombination nearly stops.** The pore surface acts as a defect
sink for interstitials, which are mobile and reach it within picoseconds. Vacancies
in W are nearly immobile at 300 K, so the pore barely helps with them and they pile
up in the metal. Because the interstitials are removed before they can recombine,
the total number of displaced atoms (~9.3) climbs back to about the NRT
no-recombination limit. The result is a vacancy-rich region near the pore. This
matches in situ TEM of nanoporous Nb, where the primary damage appeared as
distributed vacancies (Howard et al. 2026).

**Nanowires: same mechanism, but preliminary.** Only the two ends of each wire were
thermostatted, so heat had to travel the length of a thin wire to escape. The 4 nm
wire ended at ~670 K instead of 300 K, so the wires mixed a surface effect with a
temperature effect. They still showed interstitials collecting on the surface and
vacancies left behind, which the properly cooled pore runs confirmed.

![D4 nanowire cascade](figures/D4nm_cascade.gif)

## Nanoporous lattice: ligaments vs nodes, 2 and 10 keV

**Setup:** a periodic 3D network of W struts (ligaments) 10 nm wide, crossing at
nodes every 20 nm (~59% porosity, ~207,000 atoms), built with `in.lattice`. The PKA
starts either in the middle of a strut (A) or at the center of a node (B). Atoms
more than 7 nm from the PKA are thermostatted, so heat leaves through the network
in all directions. A 10 keV bulk baseline (15.2 nm box, ~221,000 atoms) was added
for comparison. 2 keV runs: 15 ps, 3 seeds; 10 keV runs: 20 ps, 2 seeds (6 for bulk).

"Core" = inside the metal; "surface" = within 5 Å of a free surface. A surface
site is one with fewer than 14 neighbors inside 3.8 Å (1st + 2nd shells).

| Run | Seeds | Core vac / int | Surface vac / int | Total displaced |
|---|---|---|---|---|
| 2 keV bulk | 5 | 3.2 / 3.2 | 0 / 0 | 3.2 |
| 2 keV lattice, strut (A) | 3 | 3.3 / 3.3 | 1.3 / 1.3 | 4.7 |
| 2 keV lattice, node (B) | 3 | 2.3 / 2.3 | 0.7 / 0.7 | 3.0 |
| 10 keV bulk | 6 | 9.0 / 9.0 | 0 / 0 | 9.0 (6, 7, 6, 9, 18, 8) |
| 10 keV lattice, strut (A) | 2 | 55.5 / 1.0 | 74.5 / 129 | 130 (97, 163) |
| 10 keV lattice, node (B) | 2 | 17.0 / 5.5 | 6.5 / 18 | 23.5 (8, 39) |

NRT: 2 keV ≈ 8.9, 10 keV ≈ 44 Frenkel pairs.

| 10 keV in a strut (A) | 10 keV at a node (B) |
|---|---|
| ![10 keV strut](figures/lattice_strut_10keV_seed2_cascade.gif) | ![10 keV node](figures/lattice_node_10keV_seed1_cascade.gif) |

**At 2 keV, the network matched bulk.** Strut and node cascades left 3-5 displaced
atoms, the same as bulk within seed-to-seed scatter. The small cascade fit inside
the ligament and recombined like it would in bulk.

**At 10 keV, the 10 nm strut was too small for the cascade.** The heat spike spread
several nanometers, about as wide as the strut, so it reached the surface while
still hot. Atoms were blown out to the free surface instead of recombining: almost
every interstitial left the core, ~8x more vacancies than bulk stayed behind, and
over 100 surface atoms were displaced.

**The node was in between.** Where three struts meet, the metal is thicker in every
direction. One node cascade looked like bulk (8 displaced); the other reached a
surface (39). Defects collecting in nodes and thicker ligaments was also seen in in
situ TEM of nanoporous Nb (Howard et al. 2026).

## Thicker ligaments: 20 nm struts at 10 keV

**Setup:** the same strut network scaled up: 20 nm struts on a 40 nm period
(~59% porosity, ~1.65 million atoms), built with `scripts/build_structure.py` and
run with `in.multi`. Four 10 keV cascades were fired one after another (one at a
node, one in the middle of each of the three struts), each in fresh metal 18+ nm
from the others, 20 ps each. Run on 8 MPI cores.

| Site | Distance to nearest surface | Core vac / int | Surface vac / int |
|---|---|---|---|
| node | 12.1 nm | 11 / 11 | 0 / 0 |
| strut x | 9.7 nm | 8 / 8 | 0 / 0 |
| strut y | 9.7 nm | 10 / 10 | 0 / 0 |
| strut z | 9.7 nm | 13 / 13 | 0 / 0 |

**Thick ligaments fixed the surface damage.** None of the four cascades put a
single defect at a surface, versus ~130 displaced atoms per cascade in the 10 nm
struts. The interior damage (~10 per cascade) matched bulk (9.0 ± 4.6 over 6
seeds). Once the ligament is much larger than the cascade, the cascade behaves like
it is in bulk.

## Random nanoporous sponge (realistic structure) at 10 keV

**Setup:** real nanoporous metals made by dealloying are random, not a neat
lattice. `scripts/build_structure.py sponge` builds one with the leveled-wave
method: 33 random plane waves with a 16 nm wavelength, cut at 50% porosity, in a
40 nm periodic box (~2.0 million atoms). Ligaments are ~10 nm across (6-11 nm),
the same size as the strut lattice. Four 10 keV cascades were started at random
atoms (24-28 nm apart), so they sample the structure fairly, surfaces included.

![Random nanoporous W sponge with cascade damage](figures/sponge_defects.png)

*The sponge drawn as a see-through surface, with the defects left by the four
10 keV cascades: vacancies red, interstitials blue. Most interstitials ended up
scattered on pore surfaces. Rendered with `scripts/render_sponge.py`.*

![3 nm slice through the sponge](figures/sponge_slice.png)

*A 3 nm slice through the most damaged cascade (lower left), like an SEM
cross-section of a dealloyed nanoporous metal.*

| Cascade | Distance to nearest surface | Core vac / int | Surface vac / int | Total vacancies |
|---|---|---|---|---|
| 1 | 2.3 nm | 52 / 2 | 97 / 122 | 149 |
| 2 | 1.8 nm | 10 / 9 | 6 / 6 | 16 |
| 3 | 0.0 nm | 44 / 3 | 94 / 110 | 138 |
| 4 | 1.5 nm | 12 / 2 | 8 / 17 | 20 |

**The random structure behaved like the strut lattice.** Two of the four cascades
tore up a ligament surface (~140-150 vacancies, like the 10 nm struts' ~130); the
other two left ~2x bulk damage. Either way, almost all interstitials left the metal
and vacancies were stranded inside it. So the idealized lattice was a fair model of
a real ~10 nm nanoporous structure.

# Part 3: Kinetic Monte Carlo (KMC)

MD can only follow a cascade for ~20 ps. Vacancies in W need far longer to move,
so `scripts/kmc.py` picks up where MD stops. KMC skips the atomic vibrations and
only simulates hops: every possible hop gets a rate r = ν·exp(−E/kT), one hop is
picked at random (weighted by rate), and the clock jumps ahead by −ln(u)/R_total.

**Setup**
- Starting defects: the vacancies and interstitials from Wigner-Seitz analysis of
  each MD run. The metal shape (bulk, pore, strut lattice) comes from the same MD
  reference file, so surfaces are exactly where they were in MD.
- Interstitials glide in 1D along <111> (barrier 0.05 eV), occasionally rotating
  (0.38 eV). They recombine if they come within 2 neighbor shells of a vacancy, are
  absorbed at a surface, or count as escaped after 15 nm (standing in for distant
  sinks such as grain boundaries). They are ~10²⁰ times faster than vacancies, so
  they are run first.
- Vacancies then hop between first neighbors (E_m = 1.7 eV, ν = 10¹³ /s) for 1 s.
  A vacancy that reaches a surface is absorbed.
- 300, 600, 700, 800, 900, 1000 K; every MD run repeated with 3 KMC random seeds.

**How fast a vacancy moves**

| T | Hops per second | Time to wander 10 nm | Time to wander 1 µm (grain boundary) |
|---|---|---|---|
| 300 K | ~3×10⁻¹⁶ | longer than the age of the universe | never |
| 800 K | ~200 | ~1 s | ~2.4 hours |
| 1000 K | ~3×10⁴ | ~6 ms | ~60 s |

(t ≈ x²/6D with D ≈ a²·r.) Time grows with distance squared, so a sink 200x farther
away takes 40,000x longer to reach.

**Results** (vacancies still in the metal after 1 s, mean over MD seeds × KMC seeds)

| System | Left by MD | 300 K | 700 K | 800 K | 1000 K |
|---|---|---|---|---|---|
| Bulk, 2 keV | 3.2 | 92% | 86% | 80% | 78% |
| Pore, 2 keV | 7.7 | 98% | 65% | 11% | 0% |
| Bulk, 10 keV | 9.0 | 93% | 79% | 87% | 82% |
| 10 nm strut, 10 keV | 76 | 100% | 72% | 1% | 0% |
| Node, 10 keV | 19 | 92% | 84% | 5% | 0% |
| Random sponge, 10 keV | 44 per cascade | 98% | 56% | 3% | 0% |

![Vacancies vs time](figures/kmc_vacancies_vs_time.png)

**At 300 K nothing moves.** The vacancies MD stranded near surfaces stay there,
so at room temperature nanoporous W keeps far more damage than bulk.

**Above ~800 K the surfaces clean up.** Vacancies in struts, nodes and next to
pores reach a surface within milliseconds to a second and are absorbed. In bulk
there is no sink nearby, so 70-90% of the vacancies remain.

**Interstitials mostly escape in bulk instead of recombining.** Because they glide
along a single <111> line, they usually miss the vacancies, even at 300 K. This is
the "production bias" seen in real W: the fast interstitials leave, the vacancies
stay behind and later cluster into voids.

## Damage build-up under continuous irradiation (KMC v2)

`scripts/kmc_accumulate.py` keeps adding 10 keV cascades (taken from the MD runs
and moved to random equivalent positions) at 10⁻³ dpa/s, an ion-beam dose rate,
up to 0.03 dpa. New interstitials can now recombine with vacancies left by earlier
cascades. Bulk gets a grain-boundary sink 1 µm away (mean-field). Vacancy hops use
rejection KMC. Run with no vacancy binding (E_b = 0) and with 0.3 eV per broken
vacancy-vacancy bond, so vacancies can cluster.

Vacancies left in the metal (appm; mean of 2 seeds at 0.03 dpa unless noted):

| | 600 K | 700 K | 800 K | 900 K | 1000 K |
|---|---|---|---|---|---|
| Bulk, E_b = 0 | 1,850 | 1,530 | 1,200 | | |
| **Network, E_b = 0** | 23,300 | 6,400 | **160** | | |
| Bulk, E_b = 0.3 eV | 1,840 | 1,800 | 2,130 | 2,450 | 830* |
| **Network, E_b = 0.3 eV** | 22,950 | 22,300 | 20,500 | 6,300* | **410*** |

\* one seed; the run hit its step limit early (0.015-0.020 dpa instead of 0.03).

![Vacancy build-up](figures/kmc_accumulate.png)

## Finding the crossover temperature

To pin down where nanoporous W starts to win, the build-up KMC was rerun at nine
temperatures (600-1050 K), for both systems, with and without vacancy binding, two
seeds each (72 runs, `lammps/run_kmc_scan.sh`), and compared at the same dose,
0.015 dpa (`scripts/plot_crossover.py`).

![When nanoporous W beats bulk W](figures/kmc_crossover.png)

Vacancies in the metal at 0.015 dpa (appm):

| T (K) | Bulk, no binding | Network, no binding | Bulk, E_b = 0.3 eV | Network, E_b = 0.3 eV |
|---|---|---|---|---|
| 600 | 1,250 | 13,000 | 1,290 | 13,000 |
| 700 | 1,100 | 5,500 | 1,180 | 12,200 |
| 750 | 990 | 1,030 | 1,120 | 10,600 |
| 800 | 840 | 145 | 1,220 | 11,500 |
| 850 | 820 | 7 | 1,280 | 8,900 |
| 900 | 670 | 0 | 1,370 | 5,400 |
| 950 | 500 | 0 | 1,250 | 1,560 |
| 1000 | 300 | 0 | 720 | 220 |
| 1050 | 190 | 0 | 190 | 0 |

**Without clustering, the crossover is ~750 K.** Below it, the network piles up 5-10x
more vacancies than bulk. Above it, vacancies reach the ligament surfaces between
cascades: by 850 K the network is nearly clean (7 appm vs 820 in bulk), and from
900 K up it keeps none at all.

**With clustering, the crossover moves to ~960 K.** Bound vacancies get stuck in
clusters before reaching a surface, so the network stays 4-10x worse than bulk up
to 900 K and only wins at 1000 K (220 vs 720 appm). Real small vacancy clusters in
W are thought to bind more weakly than 0.3 eV per bond, so the true crossover is
likely between 750 and 960 K; pinning it down needs cluster energies from DFT or
from the MD potential.

Bulk also improves at the highest temperatures, as vacancies start reaching its
grain boundaries 1 µm away, but the network clears them first.

## Is nanoporous W a good idea for fusion?

It depends on temperature. Below ~700-800 K, no: surfaces strip interstitials away
and strand vacancies, and under continuous irradiation the network piles up 4-12x
more vacancies than bulk. Above the crossover, possibly yes: vacancies reach the
nearby surfaces and the network ends up cleaner than bulk, whose nearest sinks
(grain boundaries) are ~1 µm away. How hot it must be depends on vacancy
clustering: ~750 K if vacancies move alone, ~960 K if they bind into clusters.
Fusion first walls run at roughly 800-1300 K, so most of that range is above the
crossover either way, but the cooler parts of a wall would be worse off than bulk. The ligaments also have to survive the cascades. Fusion
neutrons (14.1 MeV) can give a W atom at most ~2% of their energy, so recoils reach
up to ~300 keV. In SRIM (1,000 W ions at 300 keV, density 19.35 g/cm³; `data/W_300keV_Ed90_20nm`
and `data/W_300keV_Ed90_50nm`), 664 crossed a 20 nm W layer and only 45 crossed 50 nm,
with an average stopping depth of ~24 nm and damage spreading ~10 nm to each side: the largest recoils can span a whole 20 nm ligament, but rarely a 50 nm one.
(An earlier version of this README said all of them crossed 20 nm. That was wrong.) Typical recoils are much smaller. An OpenMC test (14.1 MeV neutrons
in a 10 cm W sphere) gave ~18 keV of damage energy per collision for neutrons near
14 MeV and ~2 keV for neutrons below 1 MeV. So ~10 nm ligaments are torn up by
typical cascades, while 20 nm ligaments survive typical cascades but not the rare
highest-energy recoils.

Open concerns: helium binds to vacancies and could form bubbles before the
vacancies reach a surface; absorbing vacancies moves surface atoms, so ligaments
may coarsen or shrink over long times; and nanoporous W conducts heat worse than
dense W.

## Caveats

- One interatomic potential (Zhou EAM); results should be checked with a second one.
- MD covers 15-20 ps only; the long-time behavior comes from the simple KMC model.
- KMC model: no helium; vacancy binding is a simple pair model (E_b = 0 or 0.3 eV
  per bond) rather than real cluster energies; interstitials are single crowdions
  (no clusters or loops); the 15 nm interstitial escape distance and the mean-field
  grain-boundary sink stand in for real sinks; build-up runs use an ion-beam dose
  rate (10⁻³ dpa/s, ~10,000x a reactor) and reach only 0.03 dpa; some hot runs with
  clustering stopped early at their step limit. Rates use textbook barriers (1.7 eV
  vacancy migration), not values fit to the MD potential.
- Vacancy counts above ~1% (the 600-700 K network runs) are unphysical: real
  ligaments would form voids or collapse long before that.
- Few seeds (5 bulk 2 keV, 6 bulk 10 keV, 3 pore and 2 keV lattice, 2 for 10 keV
  lattice, 1 per wire, 1 run of 4 cascades each for 20 nm struts and the sponge);
  seed-to-seed spread is large, especially for 10 keV nodes and the sponge.
- Surface counts may include thermal surface hopping at ~300 K, not just cascade
  damage; a no-kick control run is needed to measure this background.
- The 10 keV strut runs ended slightly warm (~350 K).
- One pore size, one PKA energy, one PKA position.
- MD used 10 keV cascades only. Fusion neutrons make W recoils up to ~300 keV, and SRIM
  shows most of those can span a full 20 nm ligament (664 of 1,000); that case has not been run in MD.
- The near-match to NRT depends on E_d = 90 eV, which is not exactly this potential's
  own displacement threshold.

## Next steps

- Real vacancy-cluster binding energies (DFT literature or the MD potential) to pin
  down where the crossover is
- Add helium to the KMC: do vacancies reach a surface before He traps them?
- Reactor dose rates (~10⁻⁷ dpa/s) and higher doses, likely needing a faster
  (object KMC or rate-theory) model
- Thicker random sponges (~20 nm ligaments), which need a much larger box
- Check key cascades with a second interatomic potential

## References

- R. E. Stoller et al., "On the use of SRIM for computing radiation damage
  exposure," *Nucl. Instrum. Methods B* 310 (2013) 75–80, and erratum (2019).
- M. J. Norgett, M. T. Robinson, I. M. Torrens, "A proposed method of calculating
  displacement dose rates," *Nucl. Eng. Des.* 33 (1975) 50–54.
- ASTM E521, Standard Practice for Investigating the Effects of Neutron
  Radiation Damage Using Charged-Particle Irradiation.
- J. F. Ziegler, M. D. Ziegler, J. P. Biersack, "SRIM – The stopping and range of
  ions in matter (2010)," *Nucl. Instrum. Methods B* 268 (2010) 1818–1823.
- X. W. Zhou, R. A. Johnson, H. N. G. Wadley, "Misfit-energy-increasing dislocations
  in vapor-deposited CoFe/NiFe multilayers," *Phys. Rev. B* 69 (2004) 144113
  (source of the W EAM potential).
- A. Stukowski, "Visualization and analysis of atomistic simulation data with
  OVITO," *Modelling Simul. Mater. Sci. Eng.* 18 (2010) 015012.
- E. M. Bringa et al., "Are nanoporous materials radiation resistant?"
  *Nano Lett.* 12 (2012) 3351–3355.
- D. Vizoso et al., "Size-dependent radiation damage mechanisms in nanowires and
  nanoporous structures," *Acta Mater.* 215 (2021) 117018.
- L. E. Howard et al., "Radiation response and machine learning analysis of in situ
  TEM thermally dealloyed nanoporous niobium," *J. Mater. Res.* 41 (2026) 3807–3823.
- J. Worden, C. Hin, "Molecular dynamics simulation of nanoporous tungsten,"
  *Int. J. Refract. Met. Hard Mater.* 134 (2026) 107462.
- R. Díaz-Rodríguez et al., "Highly porous tungsten for plasma-facing applications
  in nuclear fusion power plants," *Nucl. Fusion* 60 (2020) 096017.

## License and citation

Code is released under the MIT License (see `LICENSE`). If you use this work, please cite it using the "Cite this repository" button on GitHub (from `CITATION.cff`), or cite the archived version: https://doi.org/10.5281/zenodo.25610292
