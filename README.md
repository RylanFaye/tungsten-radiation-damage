# Radiation damage in tungsten: SRIM, molecular dynamics, and kinetic Monte Carlo

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25610292.svg)](https://doi.org/10.5281/zenodo.25610292)

Simulations of radiation damage in tungsten, the leading plasma-facing material
for fusion reactors, in three parts:

1. **SRIM + NRT dpa.** 10 keV He and 600 keV W self-ions in W. Python scripts turn
   raw SRIM output into displacement damage (NRT dpa) with the damage-energy method
   recommended by Stoller et al. (2013), then combine the two runs into a dual-beam
   (He + W) surrogate for fusion damage with helium.
2. **LAMMPS molecular dynamics.** 2, 10 and 40 keV collision cascades in bulk W, W
   nanowires, W next to a nanopore, nanocrystalline W, and nanoporous W networks with 10 nm and
   20 nm ligaments, to test whether free surfaces (as in nanoporous W) reduce
   the damage that survives.
3. **Kinetic Monte Carlo.** Takes the defects left at the end of each MD run and
   follows them for up to 1 second at 300-1000 K, to see what free surfaces do
   once vacancies can move.

**Main result:** at an ion beam's pace, nanoporous W is worse than bulk when it's cold and better when it's hot.

- **Right after a hit (MD),** the middle of a 10 nm ligament keeps about 2x more vacancies than bulk (21 vs 11 per 10 keV cascade).
- **Harder hits (40 keV)** make 20 nm strands a gamble, hot or cold. A typical strand hit is close to bulk (middle values 31 and 26 vacancies), but
  a few are much worse, up to 282. They pull the strand average up to 45, against 27 for bulk. 11 of 60 strand hits left a big clump, and
  one in six blew a big crater.
- **Many 40 keV hits in a row (KMC)** move the switch up a little if vacancies move alone (722 K, 708 K with 10 keV hits) and more if they cluster (893 K, up from 810 K).
  At an ion beam's pace, clumps from the worst hits last even in hot strands: at 900 K strands hold about as much as bulk (3,170 vs 3,540 per million).
  At a reactor's pace the clumps have time to fall apart, and strands are nearly empty by 750 K.
- **Cold, the gap grows with every hit (KMC).** In bulk W, 85% of the vacancies get filled back in by loose atoms. In 10 nm ligaments
  only 13% do, because most of the loose atoms have already left through the surface. At 600 K and 0.1 dpa the ligaments
  hold about 6.5x more vacancies than bulk. The size of that gap depends a lot on one setting (3x to 43x, see
  [What the answer depends on](#what-the-answer-depends-on)).
- **Hot, it flips.** Above about **700 K** if vacancies move alone, or **830 K** if they cluster, vacancies reach the surface
  before the next hit, and the ligaments end up far cleaner than bulk.
- **Slower damage flips it sooner.** At a reactor's 10⁻⁷ dpa/s the switch drops to about 520 K if vacancies move alone and 620 K
  if they cluster.
- **Voids.** Hot bulk W fills with voids at reactor speed. Starting from the void spacing measured in neutron-irradiated W, bulk holds
  3,700 to 4,500 vacancies per million atoms in voids at 873-1473 K, and 20 nm strands hold 18 to 125.
- **Nanocrystalline W** (20 nm grains) follows the same pattern and flips a little sooner than strands (about 670 to 750 K). The model
  treats its grain edges as perfect, so that is a best case.

**Changed on December 29, 2026:** the strand results now use the Mason (2017) force model, and a mistake in how hits were placed is fixed.
The two old problems pushed in opposite directions, so the main result barely moved. See [Corrections](#corrections).

![Vacancies left in solid, nanoporous and nanocrystalline tungsten](figures/kmc_mason.png)

![10 keV cascade in a 10 nm nanoporous W ligament](figures/lattice_strut_10keV_seed2_cascade.gif)

*A 10 keV cascade in a 10 nm ligament, from the first batch (Zhou force model). The newer model leaves less damage inside.*

Self-directed winter break 2026 project by Rylan Faye (Nuclear Engineering,
University of Tennessee, Knoxville).

## Repository layout

```
data/        raw SRIM output per run (+ derived.csv), md_defect_counts.csv, md_multi_cascades.csv, kmc_results.csv,
             mason_hits.json (every Mason hit as a list of missing and extra atoms), kmc_mason.csv, kmc_mason_checks.csv,
             real_hits.csv (the 40 keV hits), real_hits.json (the same hits atom by atom), kmc_real_hits.csv, kmc_real_hits_checks.csv,
             kmc_real_hits_reactor_speed.csv, kmc_straight_10keV.csv
scripts/     srim_to_dpa.py    - one SRIM run -> NRT dpa and ion concentration vs. depth
             combine_runs.py   - He + W runs at separate fluences -> dpa, He, He/dpa
             count_defects.py  - Wigner-Seitz defect counts for every single-cascade LAMMPS run (OVITO)
             build_structure.py - builds large porous structures (strut lattice or random sponge)
             analyze_multi.py  - per-cascade defect counts and surface distance for multi-cascade runs
             build_three.py, build_strand.py, build_big.py, build_rerun.py - build the boxes for the Mason runs
             count_hits.py, plot_compare.py - count and plot the missing atoms each hit left
             count_real_hits.py, plot_real_hits.py - same for the 40 keV hits, with craters and moving grain edges handled
             extract_hits.py   - turns the finished Mason runs into data/mason_hits.json for the KMC
             extract_real_hits.py - same for the 40 keV hits, into data/real_hits.json
             plot_real_kmc.py  - plots the KMC with 40 keV hits against 10 keV hits
             recoil_energies.py - how hard fusion neutrons hit tungsten atoms, from the tokamak model
             kmc.py            - kinetic Monte Carlo of defects after each MD run (300-1000 K)
             kmc_fast.py, kmc_fast.c - KMC damage build-up from many cascades at an ion-beam dose rate
             kmc_mason.py      - same KMC with the Mason hits: solid, strands and nanocrystalline (reads data/mason_hits.json)
             plot_kmc_mason.py - plots kmc_mason.py and kmc_voids.py together
             kmc_voids.py, kmc_voids.c - KMC at a reactor dose rate, starting with voids at the measured spacing
             plot_kmc_fast.py  - plots the older kmc_fast.py runs (Zhou hits)
             void_growth.py    - void growth in solid W vs strands, matched to neutron-irradiation data
             strand_heat.py    - how fast hot strands merge and thicken, set by tungsten fuzz experiments
             render_sponge.py  - renders the sponge as a see-through surface with its cascade defects
             kmc_accumulate.py, plot_crossover.py - first version of the build-up KMC, replaced by kmc_fast.py (see Corrections)
lammps/      01_perfect   - perfect-crystal check (in.perfect)
             02_cascade   - bulk cascades, seeds 1-5 (in.cascade)
             03_nanowire  - nanowire cascades, D = 4, 6, 10 nm (in.nanowire)
             04_pores     - cascades next to a 4 nm pore, seeds 1-3 (in.pores)
             05_lattice   - nanoporous strut lattice, 2 and 10 keV, strut vs node (in.lattice)
             06_bulk10keV - 10 keV bulk baseline, seeds 1-2
             07_thick_struts - 20 nm strut network, four 10 keV cascades per run (in.multi)
             08_sponge    - random nanoporous sponge, ~10 nm ligaments, four 10 keV cascades
             09_near_surface - 12 random hits in a 20 nm strand, Zhou model
             10_compare   - solid, 20 nm strand and nanocrystalline, 24 hits each, Mason model
             11_real_hits - 90 hits at 40 keV: 60 in 20 nm strands, 18 in solid, 12 in nanocrystalline, Mason model
             12_mason_rerun - 10 nm strands (16 hits) and the random sponge, Mason model
             run_compare.sh, run_near_surface.sh - run those two batches
             run_mason_rerun.sh, run_real_hits.sh, run_more_cold.sh, run_more_hot.sh - 10 nm strands and sponge again, and 40 keV hits (Mason model)
             run_overnight.sh - runs all lattice + 10 keV bulk jobs in order
             run_multi.sh  - builds and runs the large multi-cascade structures on MPI
             run_overnight2.sh, run_overnight3.sh - extra bulk seeds, sponge, and KMC batches
             run_kmc_scan.sh - temperature scan for the first version of the KMC (see Corrections)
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
caffeinate -i bash lammps/run_compare.sh   # solid, strand and nanocrystalline (Mason model, ~9 hours)
python scripts/count_hits.py        # needs scipy
python scripts/plot_compare.py
caffeinate -i bash lammps/run_real_hits.sh  # 40 keV hits (Mason model, overnight)
python scripts/count_real_hits.py   # about 15 min, needs scipy and the big LAMMPS files
python scripts/plot_real_hits.py
caffeinate -i bash lammps/run_more_cold.sh  # 30 more hits at 300 K (~7 hours). Counts them at the end
caffeinate -i bash lammps/run_more_hot.sh   # 24 more strand hits at 900 K (~6 to 7 hours). Counts them at the end
python scripts/kmc.py               # KMC on every MD run (~10 min)
python scripts/kmc_mason.py         # damage build-up at ion-beam speed (~50 min on 2 cores). Needs scripts/kmc_fast.c and a C compiler
python scripts/kmc_mason.py --hits data/real_hits.json --energy 40 --systems solid straight20 --buried-only --even-temps --seeds 1 2 3 4 --temps 600 700 750 800 850 900 950 1000 --out data/kmc_real_hits.csv   # 40 keV hits (~13 min on 4 cores)
python scripts/kmc_mason.py --hits data/real_hits.json --energy 40 --systems straight20 --buried-only --even-temps --rates 1e-7 --eb 0.3 --seeds 1 --temps 550 600 650 700 750 800 900 --out data/reactor_speed.csv   # same at a reactor's pace
python scripts/kmc_mason.py --systems straight20 --buried-only --seeds 1 2 --temps 600 700 750 800 850 900 950 1000 --out data/kmc_straight_10keV.csv   # 10 keV hits, same strand
python scripts/plot_real_kmc.py
python scripts/kmc_voids.py         # reactor speed, starting with voids (~20 min on 2 cores)
python scripts/plot_kmc_mason.py    # plots data/kmc_mason.csv and data/kmc_voids.csv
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

- Everything up to [Second force model](#second-force-model-solid-strands-and-nanocrystalline) uses the Zhou force model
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
over 100 surface atoms were displaced. (With the Mason model it is 1.2 to 1.8x bulk inside, not 8x. See [Second force model](#second-force-model-solid-strands-and-nanocrystalline).)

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

## Second force model: solid, strands and nanocrystalline

This batch compares solid, nanoporous and nanocrystalline W with a force model that was built for vacancies,
[Mason, Nguyen-Manh and Becquart (2017)](https://doi.org/10.1088/1361-648X/aa9776). Its authors say it also gets
surface energies right, which other popular W models of this type don't. That matters a lot for thin strands.

**Setup:** 10 keV hits, 12 at 300 K and 12 at 900 K for each kind, 20 ps each. The strands are 20 nm wide,
hit at the same 12 random spots as an earlier batch with the Zhou model (`09_near_surface`). The
nanocrystalline box is 30 nm wide with 6 grains about 20 nm across, to match the strands. "Inside" means
more than 5 Å from a surface or grain edge. Built with `build_three.py`, counted with `count_hits.py`.

![Missing atoms per hit](figures/mason_compare.png)

| Missing atoms inside, average per hit | 300 K | 900 K |
|---|---|---|
| Solid | 11.2 | 10.1 |
| 20 nm strand | 12.6 | 12.8 |
| Nanocrystalline, 20 nm grains | 9.2 | 8.2 |

With the Zhou model, 4 of the 12 strand hits left 59 to 86 missing atoms inside. The same spots with the
Mason model:

| Hit | Zhou, 300 K | Mason, 300 K | Mason, 900 K |
|---|---|---|---|
| 3 | 65 | 16 | 15 |
| 5 | 59 | 9 | 6 |
| 6 | 86 | 19 | 17 |
| 9 | 81 | 14 | 13 |

**The bad surface hits were mostly the old force model.** They can still happen: hit 12 left 40 missing atoms
at 900 K, the only one of the 24 Mason strand hits above 23. Right after a hit, all three kinds look about the same.
The difference should come later, when vacancies move and reach a surface or a grain edge.

**10 nm strands and the random sponge, run again.** Same shapes and spots as the first batch, 4 hits per spot and temperature:

| Missing atoms per hit | Zhou, 300 K | Mason, 300 K | Mason, 900 K |
|---|---|---|---|
| Middle of a 10 nm strand, inside | 55.5 | 13.2 | 18.0 |
| Middle of a 10 nm strand, surface included | 130 | 78 | 80 |
| Where strands cross, inside | 17.0 | 11.0 | 13.8 |
| Random sponge, inside (hits 1 to 4) | 52, 10, 44, 12 | 7, 13, 9, 28 | 17, 12, 11, 14 |
| Random sponge, surface included | 149, 16, 138, 20 | 126, 17, 54, 67 | 126, 40, 94, 50 |

Hits still tear up the surface of a thin strand, just less. What mostly went away is the big clumps deep inside.

Why the two models differ: Zhou makes new surface too cheap. Its (110) surface energy is 2.6 J/m² and Mason's is 3.5
([NIST](https://www.ctcms.nist.gov/potentials/testing/entry/2004--Zhou-X-W-Johnson-R-A-Wadley-H-N-G--W/2004--Zhou-X-W--W--LAMMPS--ipr2.html)),
against 3.3 to 4.0 from quantum calculations. That probably explains the big clumps, but nobody has tested it directly as far as I know.
Surfaces still matter at higher energies: with a third model, [Liu et al. (2023)](https://doi.org/10.1103/PhysRevB.108.054312) found more and bigger
vacancy clusters in thin foils than in bulk W.

### Harder hits: 40 keV

Fusion neutrons usually hit harder than 10 keV. Folding the [tokamak model's](https://github.com/RylanFaye/tokamak-neutron-damage) neutrons
with basic collision physics (`recoil_energies.py`) puts half of the damage in hits above about 59 keV.

![Reactor hit energies](figures/reactor_hit_energies.png)

So I ran 36 hits at 40 keV, 6 for each material and temperature (`run_real_hits.sh`). The cold strands varied so much that I ran 30 more at 300 K:
24 in strands and 6 in solid (`run_more_cold.sh`). Then I ran 24 more strand hits at 900 K (`run_more_hot.sh`), because a reactor wall is hot. `count_real_hits.py` counts all 90.

![40 keV hits](figures/real_hits.png)

| Missing atoms inside, average per 40 keV hit | 300 K | 900 K |
|---|---|---|
| Solid | 28.0 (18 to 42, 12 hits) | 24.7 (19 to 36, 6 hits) |
| 20 nm strand | 42.1 (7 to 152, 30 hits) | 48.8 (3 to 282, 30 hits) |
| Nanocrystalline, 20 nm grains | 31.2 (18 to 45, 6 hits) | 30.0 (14 to 45, 6 hits) |

The solid averages (25 and 28) match the 24 to 30 that the arc-dpa rule for tungsten
([Nordlund et al. 2018](https://doi.org/10.1038/s41467-018-03415-5)) gives at this energy.

**Strands are a gamble, hot or cold.** A typical strand hit is close to solid: the middle hit left 31 missing atoms in strands and 26 in solid, which is too close to call
(300 and 900 K together, 60 strand and 18 solid hits, Mann-Whitney test, p = 0.36). But 20 of the 60 strand hits left more than the worst solid hit (42), and 15 left less than the best one (18).
The bad ones pull the strand average up to 45, against 27 for solid (95% range of the gap 7 to 32, Welch t-test, p = 0.006). Heat makes no clear difference to a
single hit (42 cold, 49 hot, p = 0.60).

**The worst strand hits leave clumps.** 11 of the 60 left a clump of 10 or more touching missing atoms: 6 of 30 cold and 5 of 30 hot. The biggest three had 148, 146 (both hot) and 96.
In 18 solid hits the biggest clump was 3. Eleven out of 60 against none out of 18 is suggestive but not proof (Fisher test, p = 0.06).

I checked the biggest hits atom by atom. The 299 missing atoms from the worst one (282 of them inside) are all accounted for: 222 ended up on the strand's surface, 31 flew off and 45 are loose atoms still inside,
which leaves 1. The two biggest clumps are flat, and the crystal has already started to close over them.

**Loose atoms get out of a strand.** In solid W every missing atom still has its loose atom somewhere inside, so they can find each other again.
In a strand only 7 (cold) to 12 (hot) loose atoms are left inside for every 42 to 49 missing ones. The rest end up on the surface or fly off.

**Some strand hits blow a crater.** Here a crater means missing atoms joined to a hole in the surface. 10 of the 60 strand hits left a crater of 50 or more missing atoms, 5 cold and 5 hot.
The biggest was 608, and 112 atoms flew off the strand in that hit. Solid and nanocrystalline W have no open surface, so they can't do that. The
missing atoms in the table leave craters out.

Two counting details: missing atoms on the outermost layer of a strand aren't counted, and in nanocrystalline W I left out spots where a grain edge had moved,
because the crystal there is only turned, not missing atoms.

The main KMC runs below still use the 10 keV hits. [Harder hits in the KMC](#harder-hits-in-the-kmc) swaps these in.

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

**Results** (vacancies still in the metal after 1 s, mean over MD seeds × KMC seeds, Zhou hits)

| System | Left by MD | 300 K | 700 K | 800 K | 1000 K |
|---|---|---|---|---|---|
| Bulk, 2 keV | 3.2 | 92% | 86% | 80% | 78% |
| Pore, 2 keV | 7.7 | 98% | 65% | 11% | 0% |
| Bulk, 10 keV | 9.0 | 93% | 79% | 87% | 82% |
| 10 nm strut, 10 keV | 76 | 100% | 72% | 1% | 0% |
| Node, 10 keV | 19 | 92% | 84% | 5% | 0% |
| Random sponge, 10 keV | 44 per cascade | 98% | 56% | 3% | 0% |

![KMC summary](figures/kmc_summary.png)

![Vacancies vs time](figures/kmc_vacancies_vs_time.png)

**At 300 K nothing moves.** The vacancies MD stranded near surfaces stay there.

**Above ~800 K the surfaces clean up.** Vacancies in struts, nodes and next to
pores reach a surface within milliseconds to a second and are absorbed. In bulk
there is no sink nearby, so 70-90% of the vacancies remain.

**Interstitials mostly escape in bulk instead of recombining.** Because they glide
along a single <111> line, they usually miss the vacancies, even at 300 K. This is
the "production bias" seen in real W: the fast interstitials leave, the vacancies
stay behind and later cluster into voids.

## Damage build-up at ion-beam speed

`scripts/kmc_mason.py` keeps adding 10 keV cascades (the Mason hits from Part 2, dropped anywhere in the metal) at 10⁻³ dpa/s, an ion-beam
dose rate, up to 0.1 dpa. New interstitials can recombine with vacancies left by earlier cascades. Bulk gets a grain-boundary sink 1 µm away
(mean-field). It was run with no vacancy binding (E_b = 0) and with 0.3 eV per broken vacancy-vacancy bond, so vacancies can cluster.

- **10 nm strands:** all 16 hits, half from the middle of a strand and half from where strands cross
- **20 nm strands:** within 5 nm of a surface, the hits that started that close to one (22 of them). Deeper, the bulk and deep strand hits
- **Nanocrystalline:** 20 nm cubes of crystal. Anything that reaches a grain edge is gone, which is a best case

![Vacancies left in solid, nanoporous and nanocrystalline tungsten](figures/kmc_mason.png)

Vacancies in the metal at 0.1 dpa (per million atoms, mean of 3 repeats):

| T (K) | Bulk, no binding | 10 nm | 20 nm | Nanocrystalline | Bulk, E_b = 0.3 eV | 10 nm | 20 nm | Nanocrystalline |
|---|---|---|---|---|---|---|---|---|
| 600 | 3,310 | 21,380 | 17,170 | 9,250 | 3,420 | 22,100 | 18,380 | 9,910 |
| 700 | 2,500 | 2,330 | 4,730 | 1,620 | 3,230 | 18,860 | 15,870 | 6,540 |
| 750 | 2,230 | 370 | 950 | 300 | 4,190 | 14,890 | 14,530 | 4,150 |
| 800 | 1,960 | 50 | 210 | 65 | 5,540 | 9,460 | 11,810 | 1,860 |
| 850 | 1,560 | 2.4 | 53 | 10 | 6,700 | 4,890 | 6,890 | 92 |
| 900 | 1,050 | 0 | 12 | 1.3 | 5,530 | 480 | 1,180 | 2.5 |
| 950 | 640 | 0 | 2.3 | 0 | 2,570 | 39 | 70 | 0 |
| 1000 | 390 | 0 | 0.3 | 0 | 950 | 7.2 | 11 | 0 |
| 1050 | 210 | 0 | 0 | 0 | 250 | 0 | 1.5 | 0 |

**Cold, strands pile up vacancies because loose atoms escape.** At 600 K, 85% of the vacancies in bulk get filled back in by interstitials. In
10 nm strands it's 13%, and in 20 nm strands 29%. Most of the missing partners had already left through the surface during the MD hit. So
even though a hit leaves only 1.6x more vacancies in a 10 nm strand on average, after many hits the strand holds 6.5x more.

**Hot, strands win.** Without clustering they start beating bulk at 696 K (10 nm) and 721 K (20 nm). With clustering it's 831 K and
851 K, because vacancies get stuck in clusters first. Nanocrystalline W switches at about 670 to 690 K and 749 K. By 1000 K, 10 nm strands hold roughly
100x less than bulk or better. That is only a vacancy or two in the whole box, so don't read more into it.

**Published work agrees on the cold half.** [Panizo-Laiz et al. (2019)](https://doi.org/10.1088/1741-4326/ab26e9) (I only read the abstract) found more vacancies in
nanostructured W than in single-crystal W from 300 to 573 K.

### What the answer depends on

Each row changes one thing (10 nm strands, 0.1 dpa, 10⁻³ dpa/s unless noted), with 1 or 2 repeats each. The slower speeds are in
`data/kmc_mason.csv` and the rest in `data/kmc_mason_checks.csv`. Every row can be rerun with an option of `kmc_mason.py`, except the Zhou hits.

| Change | Strands vs bulk at 600 K | Switch, moving alone | Switch, clustering |
|---|---|---|---|
| **Main runs** (loose atoms count as gone after 15 nm, hop energy 1.7 eV) | 6.5x | 696 K | 831 K |
| Loose atoms count as gone after 7.5 nm | 3.4x | 660 K | 792 K |
| After 30 nm | 15x | 720 K | 869 K |
| After 60 nm | 41 to 43x | 749 K | 944 K |
| Vacancies hop with 1.85 eV, [the top of the measured range](https://doi.org/10.1063/1.5082150) | 7.0x | 762 K | 890 K |
| Only hits made at 300 K | 5.8 to 7.2x | 698 K | 855 K |
| Only hits made at 900 K | 6.5 to 6.8x | 694 K | 816 K |
| Vacancies in open surface dents left out | 5.0 to 5.5x | 682 K | 805 K |
| Old Zhou hits, placement mistake fixed | 20 to 22x | 728 K | 939 K |
| Slower damage, 10⁻⁵ dpa/s | 0.9x alone, 4.1x clustering | 596 K | 717 K |
| Reactor speed, 10⁻⁷ dpa/s | far less alone, 1.8x clustering | 517 K | 621 K |

**The escape distance matters most when it's cold.** A loose atom in bulk W counts as gone after 15 nm, standing in for sinks farther away. If it can
really travel farther, it heals more of bulk and strands look even worse. Strands were worse when cold in every version, so that part holds. How
much worse is not pinned down.

**Above about 1% vacancies the model stops making sense.** Cold strands pass 2% at 0.1 dpa. Real metal would collapse into voids or
loops first.

### Harder hits in the KMC

Does the answer change when every hit is 40 keV? I ran the same KMC with the 78 solid and strand hits from
[Harder hits: 40 keV](#harder-hits-40-kev). They are almost as wide as a 20 nm strand, so each one lands at the same depth the MD put it. I also reran the
10 keV hits in the same straight strand, so only the hits differ. Open craters are left out in both.

![KMC with 40 keV and 10 keV hits](figures/kmc_real_hits.png)

| | 10 keV hits | 40 keV hits |
|---|---|---|
| Strand vs bulk at 600 K, moving alone | 4.3x more | 6.6x more |
| Strand vs bulk at 600 K, clustering | 4.3x more | 6.5x more |
| Switch, moving alone | 708 K | 722 K |
| Switch, clustering | 810 K | 893 K |
| Strand vs bulk at 900 K, clustering | 95x less | 1.1x less |
| Strand vs bulk at 1000 K, clustering | about 300x less | 4.4x less |

**If vacancies move alone, the switch barely moves.** It stays between 718 and 724 K whichever hits I use.

**If vacancies cluster, big hits leave clumps that last.** A strand at 900 K still holds 3,170 per million after 40 keV hits and only 58 after 10 keV hits.
So at an ion beam's pace, the 10 keV runs made hot strands look much cleaner than they should.

**It doesn't matter much if the hits were made cold or hot.** The table uses both equally often (`--even-temps`). Here is each kind alone (4 repeats, `data/kmc_real_hits_checks.csv`):

| 40 keV hits used, clustering | Strand vs bulk at 600 K | Switch | Left in a strand at 900 K | Left in bulk at 900 K |
|---|---|---|---|---|
| Only the hits made at 300 K | 6.0x more | 879 K | 2,840 per million | 3,690 per million |
| Both equally | 6.5x more | 893 K | 3,170 | 3,540 |
| Only the hits made at 900 K | 7.1x more | 912 K | 4,760 | 3,480 |

Two of the 30 hot strand hits supply about a third of all the missing atoms from the hot ones, so the hot row leans on just those two.

**A reactor is about 10,000 times slower, and that helps.** At 10⁻⁷ dpa/s the box is hit about every 40 minutes, so a clump in a hot strand can fall apart before the next hit
(clustering, 1 repeat, `data/kmc_real_hits_reactor_speed.csv`):

| 10⁻⁷ dpa/s | 600 K | 650 K | 700 K | 750 K | 800 K |
|---|---|---|---|---|---|
| 20 nm strand | 13,600 | 3,730 | 124 | 15 | 0 |
| Bulk | 5,220 | 2,170 | 332 | not run | not run |

That puts the switch near 670 K, compared with about 620 K for 10 keV hits. Bulk also empties out when hot here, which is wrong (see the next section), so only the strand row
says much above 700 K.

Limits: 60 strand hits and 18 bulk hits, with only 6 bulk hits at 900 K. The KMC treats a clump as loose vacancies that let go one at a time. The two biggest clumps in MD were flat and had started to
close up, and a closed-up clump could last much longer or slide out to the surface. Strand boxes are 41 nm long, and hits above 40 keV are still missing.

## Reactor speed: starting with real voids

At a reactor's 10⁻⁷ dpa/s, `kmc_mason.py` (and `kmc_fast.py` before it) says hot bulk W ends up with zero vacancies. That is wrong.
Neutron-irradiated W has voids from 873 to 1473 K
([KIT study](https://publikationen.bibliothek.kit.edu/1000151465/149582032)). The simulated box is only
hit about once every 2,000 seconds, and at 1000 K a loose vacancy is gone in about 6 seconds, so
there is never anything around to start a void.

`scripts/kmc_voids.py` fixes this by putting tiny starter voids in the metal at the measured spacing.
Vacancies then walk until they hit a void (which grows), a surface or a grain boundary. One number is
fitted: how many displaced atoms end up as loose vacancies, set so bulk matches the 1173 K
measurement. The same number is used for every other temperature and for the strands.

Vacancies held in voids at ~0.9 dpa (appm):

| T (K) | Measured, solid W | Bulk W | 20 nm strands | 10 nm strands |
|---|---|---|---|---|
| 873 | 6,100 | 4,400 | 43 to 59 | 26 to 32 |
| 1173 | 4,400 | 4,400 | 74 to 99 | 39 to 49 |
| 1273 | 7,700 | 4,500 | 69 to 91 | 41 to 52 |
| 1373 | 9,100 | 3,700 | 18 to 22 | 9 to 12 |
| 1473 | 3,200 | 4,200 | 91 to 125 | 61 to 74 |

The low number gives strands the same vacancy supply as bulk. The high number adds the extra
vacancies MD found in the middle of a 10 nm strand (21 vs 10.6 per cascade, Mason). Strands this thin start to thicken above
~900 K, so their hotter rows assume a shape they would not keep for long. The 1373 K row has the
fewest voids per box, so it is the noisiest (about ±15% for bulk).

**Test on data that was not used in the fit:** W ions at 1350 K, voids in bulk W (appm).

| Dose | Measured | Model |
|---|---|---|
| 0.1 dpa | 1,200 | 460 |
| 0.5 dpa | 3,500 | 2,300 |
| 2.3 dpa | 4,600 | 10,900 |

The model is within a factor of about 3 but keeps growing voids at high dose, where real growth
slows down.

## Do strands stop voids from growing?

`scripts/void_growth.py` does the same thing with an equation instead of random walks, so it can also
look at higher doses and thicker strands. Voids are given the measured spacing, and loose vacancies either
reach a void or a surface. One number is fitted: 0.50% of displaced atoms end up as loose
vacancies, set so solid W matches 0.44% void volume at 900 °C and 0.9 dpa. With that same
number the model gives 0.41 to 0.45% at 600, 1000, 1100 and 1200 °C, against 0.32 to 0.91%
measured, so it is good to about a factor of 2.

![Void growth](figures/void_growth.png)

| | Void volume at 0.9 dpa | After 1 year (4.7 dpa, extrapolated) |
|---|---|---|
| Solid W | 0.44% | 2.3% |
| 50 nm strands | 0.025 to 0.035% | 0.2 to 0.3% |
| 20 nm strands | 0.006 to 0.008% | 0.02 to 0.04% |
| 10 nm strands | 0.004 to 0.005% | 0.007 to 0.01% |

The low number gives strands the same vacancy supply as solid W. The high number adds the
extra vacancies MD found near surfaces (21 vs 10.6 per cascade, Mason).

**Thin strands should hold far fewer voids than solid W**, because most vacancies reach a
surface first. At 0.9 dpa, 20 nm strands hold about 50 to 70x less void volume.

**The 1-year number for solid W is probably too high.** The model keeps growing voids at a
steady pace, but [W ions at 1350 K](https://conferences.iaea.org/event/403/contributions/35109/attachments/19603/33647/MoD-PMI-presentation-Zibrov.pdf)
gave 0.12% void volume at 0.1 dpa, 0.35% at 0.5 dpa and only 0.46% at 2.3 dpa, so growth
levels off.

Limits: voids are assumed to start as often in a strand as in solid W, and helium, rhenium
and voids shrinking at high temperature are left out. The measurements come from a fission reactor, which makes far less helium than
fusion would. Data: [KIT study](https://publikationen.bibliothek.kit.edu/1000151465/149582032).

## Do thin strands survive the heat?

Atoms crawl along hot surfaces, so thin strands slowly merge and thicken.
`scripts/strand_heat.py` uses the standard surface-diffusion rule (thickness to the 4th
power grows with time) with 3.14 eV [measured on tungsten tips](https://doi.org/10.1103/PhysRev.119.85).
The speed is set by tungsten fuzz baked at 1273 K ([Wong et al. 2020](https://doi.org/10.1016/j.nme.2020.100730)).
It agrees with that paper's 40 minute bakes that were not used in the fit: barely changed at
1073 K, starting to shrink at 1173 K and gone at 1423 K.

![Strand thickening](figures/strand_heat.png)

| 20 nm strands | Starts to thicken after | Thickness after 1 year |
|---|---|---|
| 850 K | 4 to 60 years | 20 to 21 nm |
| 900 K | 5 months to 6 years | 21 to 27 nm |
| 950 K | 18 days to 9 months | 25 to 43 nm |
| 1000 K | 3 days to 6 weeks | 35 to 68 nm |
| 1100 K | 3 hours to 2 days | 77 to 152 nm |

**20 nm strands should stay thin up to about 850-900 K, not 1000 K.** The range comes from
fuzz strand widths (30-50 nm). Radiation, helium and hydrogen on the surface could speed
this up or slow it down and are not included.

## Is nanoporous W a good idea for fusion?

It depends on temperature and on how fast the damage comes. At an ion beam's pace, below ~700 K, no: loose atoms escape through the surface and
the vacancies stay. Above the switch, possibly yes: vacancies reach the nearby surfaces and the network ends up cleaner than bulk, whose nearest
sinks (grain boundaries) are ~1 µm away. The switch is at ~700 K if vacancies move alone and ~830 K if they cluster, up to ~890 K if
vacancies hop more slowly than assumed or the hits are harder (40 keV). At a reactor's pace it comes sooner (~520 to 620 K).
Fusion first walls run at roughly 800-1300 K, so most of that range is above the
switch either way. The ligaments also have to survive the cascades. Fusion
neutrons (14.1 MeV) can give a W atom at most ~2% of their energy, so recoils reach
up to ~300 keV. In SRIM (1,000 W ions at 300 keV, density 19.35 g/cm³; `data/W_300keV_Ed90_20nm`
and `data/W_300keV_Ed90_50nm`), 664 crossed a 20 nm W layer and only 45 crossed 50 nm,
with an average stopping depth of ~24 nm and damage spreading ~10 nm to each side: the largest recoils can span a whole 20 nm ligament, but rarely a 50 nm one.
Typical recoils are much smaller. An OpenMC test (14.1 MeV neutrons
in a 10 cm W sphere) gave ~18 keV of damage energy per collision for neutrons near
14 MeV and ~2 keV for neutrons below 1 MeV. With the Mason model, typical cascades disturb the surface of 10 nm ligaments but leave only about 2x more vacancies inside than bulk. The rare
highest-energy recoils can still cross a 20 nm ligament.

Open concerns: helium binds to vacancies and could form bubbles before the
vacancies reach a surface; absorbing vacancies moves surface atoms, so ligaments
may coarsen or shrink over long times; and nanoporous W conducts heat worse than
dense W.

## Caveats

- The 2 keV, pore, nanowire and single-hit KMC results still use the Zhou force model, which is probably too harsh near surfaces.
- The build-up KMC has only 16 hits for 10 nm strands. One of them (49 vacancies, most of them part of an open dent) supplies about 18% of the
  total. Leaving open dents out changes 6.5x to about 5x at 600 K.
- Cold, "how many times worse" depends on how far a loose atom travels before it counts as gone (see
  [What the answer depends on](#what-the-answer-depends-on)).
- New hits land on a perfect copy of the strand. They don't heat up old damage nearby, and the surface never changes shape.
- MD covers 15-20 ps only; the long-time behavior comes from the simple KMC model.
- KMC model: no helium; vacancy binding is a simple pair model (E_b = 0 or 0.3 eV
  per bond) rather than real cluster energies; interstitials are single crowdions
  (no clusters or loops); the 15 nm interstitial escape distance and the mean-field
  grain-boundary sink stand in for real sinks; build-up runs reach only 0.1 dpa; the
  reactor-speed runs are given their voids at the measured spacing and don't predict how voids start. Rates use textbook barriers (1.7 eV
  vacancy migration), not values fit to the MD potential.
- Vacancy counts above ~1% (some of the coldest network runs) are unphysical: real
  ligaments would form voids or collapse long before that.
- Few seeds (5 bulk 2 keV, 6 bulk 10 keV, 3 pore and 2 keV lattice, 2 for 10 keV
  lattice, 1 per wire, 1 run of 4 cascades each for 20 nm struts and the sponge);
  seed-to-seed spread is large, especially for 10 keV nodes and the sponge.
- Surface counts may include thermal surface hopping at ~300 K, not just cascade
  damage; a no-kick control run is needed to measure this background.
- The 10 keV strut runs ended slightly warm (~350 K).
- One pore size and one PKA position for the pore runs.
- The biggest hits in MD are 40 keV, with 6 to 30 per material and temperature. The hot solid case has only 6. Fusion neutrons make W recoils up to ~300 keV, and SRIM
  shows most of those can span a full 20 nm ligament (664 of 1,000); that case has not been run in MD. The main KMC runs use the 10 keV hits.
- The near-match to NRT depends on E_d = 90 eV, which is not exactly this potential's
  own displacement threshold.

## Corrections

Things earlier versions of this README got wrong (including the archived v1.0.0):

- **Zero vacancies in hot bulk W at reactor speed.** The KMC had no way to start a void. Replaced by
  `kmc_voids.py`. The old runs are still in `data/kmc_fast_overnight.csv`.
- **Network vacancy counts about 2x too high at 600-900 K, and crossovers of ~750 and ~960 K.** The first
  build-up KMC (`kmc_accumulate.py`) only dropped cascades at a few fixed spots. The next version gave
  ~730 and ~910 K at 0.015 dpa (~700 and ~870 K at 0.1 dpa).
- **Extra atoms put back inside the metal.** When `kmc_fast.py` moved a strand hit to a new spot, it also moved the atoms piled up on the outside
  surface, and they filled vacancies they shouldn't have. Fixing only that takes 10 nm strands from 5.8x to 22x worse than bulk at 600 K.
- **Too many vacancies per hit in thin strands (76 vs 9).** That was mostly the Zhou force model. Mason gives 21 vs 10.6 for the middle of a 10 nm
  strand. With both fixes the answer is 6.5x at 600 K, and the switches are ~700 and ~830 K at 0.1 dpa. The two mistakes had mostly canceled out.
- **"All 300 keV W ions cross 20 nm."** SRIM says 664 of 1,000 do.
- **3.3 dpa per year in the reactor wall.** The tungsten data file had a problem with fast neutrons. With TENDL-2019
  data the [tokamak model](https://github.com/RylanFaye/tokamak-neutron-damage) gives 4.7, so the 1-year void
  numbers went up.
- **Surface hits that strand 60 to 90 vacancies in 20 nm strands.** Mostly an effect of the Zhou force model.
- **"Hot strands end up almost empty after 40 keV hits."** That was based on only 6 hits made at 900 K, and none of them left a big clump. With 30 hits, 5 did,
  and at an ion beam's pace hot strands keep those clumps.

## Next steps

- Real vacancy-cluster binding energies (DFT literature or the MD potential) to pin
  down where the crossover is
- Add helium to the KMC: do vacancies reach a surface before He traps them?
- Work out how voids get started in W (helium, impurities), instead of putting them in by hand
- Thicker random sponges (~20 nm ligaments), which need a much larger box
- Hits above 59 keV, where about half of the damage in a fusion wall comes from
- Follow the two biggest clumps for longer: do they close up, slide out to the surface, or stay?
- Find out how far a loose atom really travels in W with this much damage. It decides how much worse cold strands are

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
- K. Nordlund et al., "Improving atomic displacement and replacement calculations with physically
  realistic damage models," *Nat. Commun.* 9 (2018) 1084 (arc-dpa).
- D. R. Mason, D. Nguyen-Manh, C. S. Becquart, "An empirical potential for simulating vacancy
  clusters in tungsten," *J. Phys.: Condens. Matter* 29 (2017) 505501 (second force model).
- S. Chen, Y. Peneliau, D. Bernard, "Comparison of evaluated nuclear data for neutron irradiation damage
  calculation in fusion spectra," *Fusion Eng. Des.* 171 (2021) 112594.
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
