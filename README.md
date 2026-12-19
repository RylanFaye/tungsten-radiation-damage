# Radiation damage in tungsten: SRIM + molecular dynamics

Simulations of radiation damage in tungsten, the leading plasma-facing material
for fusion reactors, in two parts:

1. **SRIM + NRT dpa.** 10 keV He and 600 keV W self-ions in W. Python scripts turn
   raw SRIM output into displacement damage (NRT dpa) with the damage-energy method
   recommended by Stoller et al. (2013), then combine the two runs into a dual-beam
   (He + W) surrogate for fusion damage with helium.
2. **LAMMPS molecular dynamics.** 2 and 10 keV collision cascades in bulk W, W
   nanowires, W next to a nanopore, and nanoporous W networks with 10 nm and
   20 nm ligaments, to test whether free surfaces (as in nanoporous W) reduce
   the damage that survives.

**Main result:** on the picosecond timescale of MD, nanoporous W never left less
damage than bulk W. Free surfaces pull interstitials out of the metal and leave
vacancies behind. Small (2 keV) cascades in a 10 nm ligament network matched bulk;
10 keV cascades tore up 10 nm ligaments (15-25x the bulk damage); 20 nm ligaments
kept 10 keV cascades away from the surface and again roughly matched bulk. Thick
ligaments avoid the harm, but any benefit from surfaces would have to come from
slow defect migration, which MD this short cannot see.

![10 keV cascade in a 10 nm nanoporous W ligament](figures/lattice_strut_10keV_seed2_cascade.gif)

Self-directed winter break 2026 project by Rylan Faye (Nuclear Engineering,
University of Tennessee, Knoxville).

## Repository layout

```
data/        raw SRIM output per run (+ derived.csv), md_defect_counts.csv, md_multi_cascades.csv
scripts/     srim_to_dpa.py    - one SRIM run -> NRT dpa and ion concentration vs. depth
             combine_runs.py   - He + W runs at separate fluences -> dpa, He, He/dpa
             count_defects.py  - Wigner-Seitz defect counts for every single-cascade LAMMPS run (OVITO)
             build_structure.py - builds large porous structures (strut lattice or random sponge)
             analyze_multi.py  - per-cascade defect counts and surface distance for multi-cascade runs
lammps/      01_perfect   - perfect-crystal check (in.perfect)
             02_cascade   - bulk cascades, seeds 1-5 (in.cascade)
             03_nanowire  - nanowire cascades, D = 4, 6, 10 nm (in.nanowire)
             04_pores     - cascades next to a 4 nm pore, seeds 1-3 (in.pores)
             05_lattice   - nanoporous strut lattice, 2 and 10 keV, strut vs node (in.lattice)
             06_bulk10keV - 10 keV bulk baseline, seeds 1-2
             07_thick_struts - 20 nm strut network, four 10 keV cascades per run (in.multi)
             run_overnight.sh - runs all lattice + 10 keV bulk jobs in order
             run_multi.sh  - builds and runs the large multi-cascade structures on MPI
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
for comparison. 2 keV runs: 15 ps, 3 seeds; 10 keV runs: 20 ps, 2 seeds.

"Core" = inside the metal; "surface" = within 5 Å of a free surface. A surface
site is one with fewer than 14 neighbors inside 3.8 Å (1st + 2nd shells).

| Run | Seeds | Core vac / int | Surface vac / int | Total displaced |
|---|---|---|---|---|
| 2 keV bulk | 5 | 3.2 / 3.2 | 0 / 0 | 3.2 |
| 2 keV lattice, strut (A) | 3 | 3.3 / 3.3 | 1.3 / 1.3 | 4.7 |
| 2 keV lattice, node (B) | 3 | 2.3 / 2.3 | 0.7 / 0.7 | 3.0 |
| 10 keV bulk | 2 | 6.5 / 6.5 | 0 / 0 | 6.5 |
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
struts. But the interior damage (~10 per cascade) was no lower than bulk (6.5, from
only 2 bulk seeds, so the difference may be scatter). Once the ligament is much
larger than the cascade, the cascade behaves like it is in bulk.

## Is nanoporous W a good idea for fusion?

In these simulations, no surface-related benefit showed up. Small cascades and
cascades in thick ligaments matched bulk; cascades that reached a surface in thin
ligaments were much worse. Fusion neutrons create W recoils of up to ~300 keV that
break into roughly 10-30 keV subcascades, so ligaments would need to be well over
10 nm, and at that size the damage looks like bulk.

The benefit reported for nanoporous metals comes from defects **migrating** to
surfaces after the cascade. In W, interstitials move fast enough that some reach a
nearby surface within picoseconds (seen in the pore runs), but vacancies only move
at high temperatures over microseconds or longer. A fusion first wall runs hot
(roughly 800-1300 K), so vacancies there would migrate, and surfaces could absorb
them over time. These 15-20 ps MD runs cannot test that; it needs longer-timescale
methods like kinetic Monte Carlo. Helium is another concern: it binds to the
vacancies stranded near surfaces, which could seed bubbles, although pores could
also let He escape. Nanoporous W also conducts heat worse than dense W.

## Caveats

- One interatomic potential (Zhou EAM); results should be checked with a second one.
- 15-20 ps only: vacancy migration in W is far too slow to see on this timescale,
  so any long-term sink benefit from surfaces is not tested.
- Few seeds (5 bulk, 3 pore and 2 keV lattice, 2 for 10 keV, 1 per wire, 1 run of
  4 cascades for 20 nm struts); seed-to-seed spread is large, especially for 10 keV
  nodes. The 10 keV bulk baseline (2 seeds) is the weakest comparison.
- Surface counts may include thermal surface hopping at ~300 K, not just cascade
  damage; a no-kick control run is needed to measure this background.
- The 10 keV strut runs ended slightly warm (~350 K).
- One pore size, one PKA energy, one PKA position.
- The near-match to NRT depends on E_d = 90 eV, which is not exactly this potential's
  own displacement threshold.

## Next steps

- More 10 keV bulk seeds, so the thick-ligament comparison is solid
- A no-kick control run of the lattice to subtract thermal surface noise
- A realistic random sponge: bicontinuous nanoporous W like Worden & Hin (2026)
- Higher temperatures (e.g., 1000 K) and multiple overlapping cascades
- Add helium (W-He potential) to see whether stranded vacancies trap it
- Kinetic Monte Carlo to follow vacancy migration to surfaces over long times,
  the regime where nanoporous W could actually help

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
