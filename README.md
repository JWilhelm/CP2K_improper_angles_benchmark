# Improper angles with a reference angle away from 0 in CP2K

The energy of an improper angle is K·(φ − φ₀)² (kind CHARMM) or ½·K·(φ − φ₀)² (kinds HARMONIC, G87, G96). CP2K calculates φ
between −180° and 180°. The current CP2K master uses the difference φ − φ₀ as it is, so that φ₀ = 180° and φ = −175° give
355° instead of 5°. This repository tests energy, forces, stress and molecular dynamics with the current CP2K master and with
the pull request, which uses the difference between −180° and 180°.

## Result

| | current CP2K master | pull request |
|---|---|---|
| energy, forces and stress of single geometries | right in 291 of 384 | right in 384 of 384 |
| molecular dynamics (NVE) | right in 6 of 9 | right in 9 of 9 |

The 93 wrong geometries are exactly those with a difference of more than 180°. Of the 291 right ones, 286 give the same energies,
forces and stress to the last digit with both builds. In the other five the difference is 180° (the coordinates with 12
decimals make it a tiny bit larger): the energy has its highest point there, and the force may point to either side; its sign
changes. The 6 MD runs that were right before are unchanged in every step. All numbers: `table_all_cases.md`.

The three wrong MD runs are all runs with φ₀ = 180°, among them ethylene with the CHARMM27 parameter file of the CP2K tests
(`par_all27_prot_lipid.pot`, improper `HA HA C C 20.0 0 180.0`), which starts planar and flies apart within the first steps.

## Test set

`cases.py` was written before the first run and lists all cases; none was removed.

- Single geometries: a chain F–C–N–H with one improper angle, all other force constants zero, so that the energy can be
  calculated by hand. `G87` and `G96` use the same lines of code as `HARMONIC`. φ₀ = 0, 35, 90, 120, 180, −120 and 16 angles φ from −180 to 175, in four kinds of input: section `&IMPROPER`
  with `KIND CHARMM` and with `KIND HARMONIC`, the same with the last two atoms exchanged (CP2K then uses −φ₀), and a CHARMM parameter file.
- Molecular dynamics, 4000 steps of 0.25 fs, 300 K: ethylene, planar CHBrCl (φ₀ = 180°, and as a control the same molecule
  with another atom order and φ₀ = 0), and the chain with the six φ₀.

The reference is calculated in `make_table.py` from the input alone: the energy from the formula with the smallest difference of the
angles, forces and stress as central differences of this energy. An MD run is right if the conserved quantity changes by less than
0.1 kcal/mol. During the preparation one trial of the ethylene run failed because of a format error in the PSF file (nine
numbers per line for angles); it was corrected before the test set was run.

## Run it again

```
python3 make_inputs.py
./run_all.sh <cp2k.psmp> <CP2K data directory> current_master 2     # name of the results, parallel runs
./run_all.sh <cp2k.psmp> <CP2K data directory> pull_request 2       # with the build of the pull request
python3 make_table.py current_master pull_request
```

Versions: CP2K commit 45d27ec517 (current master, 22 December 2026) and commit e6d9c78a69 with the pull request (the file
`mol_force.F` is the same in both commits), GCC 14.3, Open MPI 5.0.8, one MPI rank.

The cluster account name and the scratch path in the outputs were replaced by `user` and `/scratch/...` (`neutral_paths.py`).
