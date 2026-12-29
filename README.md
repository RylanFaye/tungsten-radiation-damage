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
10 keV cascade versus ~9 in bulk. Under continuous irradiation at an ion-beam damage
rate (KMC), the network holds ~5x more vacancies than bulk at 600 K, but above a
crossover temperature of **~730 K** they reach the nearby surfaces and it ends up with
far fewer. If vacancies bind into clusters, they get stuck before reaching a surface
and the crossover moves up to **~910 K**. At a reactor's much slower damage rate, hot bulk W
fills with voids instead. Starting from the void spacing measured in neutron-irradiated W,
bulk holds 3,700 to 4,500 vacancies per million atoms in voids at 873-1473 K and 20 nm strands
hold 18 to 390. A realistic random nanoporous structure
with ~10 nm ligaments behaved like the idealized strut lattice: about half of
10 keV cascades tore up a ligament surface. 20 nm ligaments survive them with
bulk-like damage.

**Update, December 28, 2026:** the numbers above use the Zhou force model. A newer one (Mason 2017) is
much kinder to strands: 20 nm strands lose about as many atoms as solid W, and the big surface
clumps mostly disappear. See [Second force model](#second-force-model-solid-strands-and-nanocrystalline).
The 10 nm strands and the random sponge are being rerun with it, so the ~76 is probably too high.

![Vacancies left in solid tungsten and strands](figures/kmc_fast.png)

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
             build_three.py, build_strand.py, build_big.py, build_rerun.py - build the boxes for the Mason runs
             count_hits.py, plot_compare.py - count and plot the missing atoms each hit left
             recoil_energies.py - how hard fusion neutrons hit tungsten atoms, from the tokamak model
             kmc.py            - kinetic Monte Carlo of defects after each MD run (300-1000 K)
             kmc_fast.py, kmc_fast.c - KMC damage build-up from many cascades at an ion-beam dose rate
             kmc_voids.py, kmc_voids.c - KMC at a reactor dose rate, starting with voids at the measured spacing
             plot_kmc_fast.py  - plots kmc_fast.py and kmc_voids.py together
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
             run_compare.sh, run_near_surface.sh - run those two batches
             run_mason_rerun.sh, run_real_hits.sh - 10 nm strands and sponge again, and 40 keV hits (Mason model)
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
python scripts/kmc.py               # KMC on every MD run (~10 min)
python scripts/kmc_fast.py --dose 0.1 --out data/kmc_fast.csv   # damage build-up at ion-beam speed
python scripts/kmc_voids.py         # reactor speed, starting with voids (~20 min on 2 cores)
python scripts/plot_kmc_fast.py     # plots data/kmc_fast_overnight.csv and data/kmc_voids.csv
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

Still running: the 10 nm strands and random sponge with the Mason model (`run_mason_rerun.sh`), and 40 keV hits
(`run_real_hits.sh`), closer to what fusion neutrons do. Folding the
[tokamak model's](https://github.com/RylanFaye/tokamak-neutron-damage) neutrons with basic collision
physics (`recoil_energies.py`) puts half of the damage in hits above about 59 keV.

![Reactor hit energies](figures/reactor_hit_energies.png)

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

## Damage build-up at ion-beam speed

`scripts/kmc_fast.py` keeps adding 10 keV cascades (taken from the MD runs and dropped anywhere in
the metal) at 10⁻³ dpa/s, an ion-beam dose rate, up to 0.1 dpa. New interstitials can recombine
with vacancies left by earlier cascades. Bulk gets a grain-boundary sink 1 µm away (mean-field).
It was run with no vacancy binding (E_b = 0) and with 0.3 eV per broken vacancy-vacancy bond, so
vacancies can cluster. In 20 nm strands, cascades within 5 nm of a surface (70% of the metal) use
the 10 nm strut MD results, and deeper ones use the bulk and 20 nm MD results.

![Vacancies left in solid tungsten and strands](figures/kmc_fast.png)

Vacancies in the metal at 0.015 dpa (appm, mean of 2 seeds):

| T (K) | Bulk, no binding | 10 nm | 20 nm | Bulk, E_b = 0.3 eV | 10 nm | 20 nm |
|---|---|---|---|---|---|---|
| 600 | 1,290 | 7,020 | 5,340 | 1,250 | 6,560 | 5,570 |
| 700 | 1,100 | 2,070 | 1,830 | 1,120 | 5,980 | 5,460 |
| 750 | 1,020 | 600 | 790 | 1,160 | 5,590 | 5,280 |
| 800 | 920 | 82 | 300 | 1,190 | 6,000 | 4,810 |
| 850 | 800 | 4 | 85 | 1,410 | 3,900 | 4,040 |
| 900 | 720 | 0 | 28 | 1,470 | 1,850 | 2,450 |
| 950 | 520 | 0 | 5 | 1,220 | 630 | 730 |
| 1000 | 350 | 0 | 1 | 680 | 170 | 150 |

**Without clustering, strands start beating bulk at ~730 K.** Below that they pile up several
times more vacancies than bulk. Above it, vacancies reach the strand surfaces between cascades.

**With clustering, the switch moves to ~910 K**, because vacancies get stuck in clusters before
they reach a surface. Real small vacancy clusters in W are thought to bind more weakly than 0.3 eV
per bond, so the true crossover is probably between 730 and 910 K. At 0.1 dpa, the dose in the plot,
both switches come a little earlier (~700 and ~870 K).

**20 nm strands start beating bulk at nearly the same temperature as 10 nm strands**, and
they survive typical cascades much better.

**Above ~1000 K these runs lose too many vacancies in bulk W.** They fall below 200 appm at 1050 K
and 0.1 dpa, while [W ions at 1350 K](https://arxiv.org/abs/2604.12612) left 1,200 appm in voids at the
same dose (white diamond in the plot). The next section deals with voids.

## Reactor speed: starting with real voids

At a reactor's 10⁻⁷ dpa/s, `kmc_fast.py` says hot bulk W ends up with zero vacancies. That is wrong.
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
| 873 | 6,100 | 4,400 | 43 to 200 | 26 to 93 |
| 1173 | 4,400 | 4,400 | 74 to 320 | 39 to 150 |
| 1273 | 7,700 | 4,500 | 68 to 310 | 41 to 140 |
| 1373 | 9,100 | 3,700 | 18 to 83 | 9 to 34 |
| 1473 | 3,200 | 4,200 | 91 to 390 | 61 to 190 |

The low number gives strands the same vacancy supply as bulk. The high number adds the extra
vacancies MD found near surfaces (76 vs 9 per cascade). Strands this thin start to thicken above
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
| 50 nm strands | 0.03 to 0.12% | 0.2 to 1.2% |
| 20 nm strands | 0.006 to 0.03% | 0.02 to 0.23% |
| 10 nm strands | 0.004 to 0.01% | 0.007 to 0.05% |

The low number gives strands the same vacancy supply as solid W. The high number adds the
extra vacancies MD found near surfaces (76 vs 9 per cascade, from the Zhou model, so probably too high).

**Thin strands should hold far fewer voids than solid W**, because most vacancies reach a
surface first. At 0.9 dpa, 20 nm strands hold 16 to 70x less void volume.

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

It depends on temperature. Below ~700-800 K, no: surfaces strip interstitials away
and strand vacancies, and at an ion-beam damage rate the network holds up to ~5x
more vacancies than bulk. Above the crossover, possibly yes: vacancies reach the
nearby surfaces and the network ends up cleaner than bulk, whose nearest sinks
(grain boundaries) are ~1 µm away. How hot it must be depends on vacancy
clustering: ~730 K if vacancies move alone, ~910 K if they bind into clusters.
Fusion first walls run at roughly 800-1300 K, so most of that range is above the
crossover either way, but the cooler parts of a wall would be worse off than bulk. The ligaments also have to survive the cascades. Fusion
neutrons (14.1 MeV) can give a W atom at most ~2% of their energy, so recoils reach
up to ~300 keV. In SRIM (1,000 W ions at 300 keV, density 19.35 g/cm³; `data/W_300keV_Ed90_20nm`
and `data/W_300keV_Ed90_50nm`), 664 crossed a 20 nm W layer and only 45 crossed 50 nm,
with an average stopping depth of ~24 nm and damage spreading ~10 nm to each side: the largest recoils can span a whole 20 nm ligament, but rarely a 50 nm one.
Typical recoils are much smaller. An OpenMC test (14.1 MeV neutrons
in a 10 cm W sphere) gave ~18 keV of damage energy per collision for neutrons near
14 MeV and ~2 keV for neutrons below 1 MeV. So ~10 nm ligaments are torn up by
typical cascades, while 20 nm ligaments survive typical cascades but not the rare
highest-energy recoils.

Open concerns: helium binds to vacancies and could form bubbles before the
vacancies reach a surface; absorbing vacancies moves surface atoms, so ligaments
may coarsen or shrink over long times; and nanoporous W conducts heat worse than
dense W.

## Caveats

- Most MD runs, and every KMC run, use the Zhou force model. Mason 2017 gives much less damage near surfaces,
  so the strand results here are probably too harsh at low temperature. The 10 nm strands, the sponge and the KMC
  still need redoing.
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
- One pore size, one PKA energy, one PKA position.
- MD used 10 keV cascades only. Fusion neutrons make W recoils up to ~300 keV, and SRIM
  shows most of those can span a full 20 nm ligament (664 of 1,000); that case has not been run in MD. 40 keV runs are in progress.
- The near-match to NRT depends on E_d = 90 eV, which is not exactly this potential's
  own displacement threshold.

## Corrections

Things earlier versions of this README got wrong (including the archived v1.0.0):

- **Zero vacancies in hot bulk W at reactor speed.** The KMC had no way to start a void. Replaced by
  `kmc_voids.py`. The old runs are still in `data/kmc_fast_overnight.csv`.
- **Network vacancy counts about 2x too high at 600-900 K, and crossovers of ~750 and ~960 K.** The first
  build-up KMC (`kmc_accumulate.py`) only dropped cascades at a few fixed spots. The fixed numbers are
  ~730 and ~910 K.
- **"All 300 keV W ions cross 20 nm."** SRIM says 664 of 1,000 do.
- **3.3 dpa per year in the reactor wall.** The tungsten data file had a problem with fast neutrons. With TENDL-2019
  data the [tokamak model](https://github.com/RylanFaye/tokamak-neutron-damage) gives 4.7, so the 1-year void
  numbers went up.
- **Surface hits that strand 60 to 90 vacancies in 20 nm strands.** Mostly an effect of the Zhou force model.

## Next steps

- Real vacancy-cluster binding energies (DFT literature or the MD potential) to pin
  down where the crossover is
- Add helium to the KMC: do vacancies reach a surface before He traps them?
- Work out how voids get started in W (helium, impurities), instead of putting them in by hand
- Thicker random sponges (~20 nm ligaments), which need a much larger box
- Finish the second force model: 10 nm strands, random sponge, 40 keV hits, then redo the KMC with those hits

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
