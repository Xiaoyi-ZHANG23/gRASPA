# WidomScanGrid example — one-shot (non-MC) Widom insertion-energy grids

Same system as `Examples/WidomEnergyGrid/` (CO2 in rigid silicalite MFI 2x2x2, 298 K, Ewald),
same output files and format, but the grid is produced by the **one-shot scan generator**
instead of Monte-Carlo Widom sampling: zero MC cycles, every voxel gets exactly `X` trials.

Rule: mc / scan / stratified grids are three observable classes that are never mixed.

## Two methods, one keyword

| `WidomEnergyGridMethod` | what one trial is | replicate pair |
|---|---|---|
| `scan` (Method 1, this `simulation.input`) | anchor atom (site 0 of the `.def`) placed exactly at the voxel center, one of `X` orientations (spherical-Fibonacci table rotated by a per-voxel seeded quaternion) | two `WidomEnergyGridSeed`s at identical `X` |
| `stratified` (Method 2, `simulation_stratified.input`) | uniform random position inside the voxel (fractional jitter through the full cell matrix) and a uniform random orientation | two seeds at identical `X` |
| `mc` (default = the production path) | one CBMC Widom insertion, binned by first-bead position | two `RandomSeed`s |

## The C-first `.def` rule (read this)

The scan anchor and the MC binning position are both **atom 0 of the molecule `.def`**. The
`CO2.def` shipped with `Examples/EnergyGrid/` and `Examples/WidomEnergyGrid/` is O-C-O ordered
(atom 0 = an oxygen); the one in this folder is **C-first** (atom 0 = `C_co2`, the molecular
center), which is what the production Widom-grid tooling uses. Never copy the O-first def into a
scan run: the grid would still be produced, but it would be a different observable.
`tools/run_widom_pair.py` refuses to stage an O-first `CO2.def` for exactly this reason.

## Run

```bash
cd Examples/WidomScanGrid
cp ../CO2-MFI/MFI-2x2x2-P1.cif .                  # the structure file of Examples/CO2-MFI (not duplicated here)
../../src_clean/nvc_main.x > output.txt          # Method 1 (scan), X = 32
cp simulation_stratified.input simulation.input  # then rerun for Method 2
```

Output under `WidomEnergyGrid/System_0/`:

- `WidomEnergyGrid_1_CO2.grid` + `_EnergyW.cube`, `_BetaF.cube`, `_EwaldW.cube` — unchanged
  9-column format, written by the unchanged writer; three additive `#` header lines carry
  `generator= method= X= scheme= seed= thresholdK= label=` and the count semantics.
- `ScanInfo_1_CO2.txt` — the reproducibility record (seed, constants, self-calibration residual,
  wall / threshold censuses, timing). Keep it with the grid.
- `WidomEnergyGrid_1_CO2_WallFraction.cube` — fraction of the `X` trials per voxel that hit a wall.
- `output.txt` prints the banner, the mandatory self-calibration residual (kernel composition vs
  the production MC energy path; must be ~0 K, hard warning above 5 K) and the cross-check line.

Grid dimensions `41 39 27` follow the production tooling's rule (`int(L / 1.0 Å)`, bumped to odd),
so this example's rows coincide 1:1 with a 1.0 Å production grid of the same cell.

## Things to try

- Same seed twice: every output file is bitwise identical (counter-based RNG, fixed traversal).
- `WidomEnergyGridSeed 999`: a genuine replicate; feed both run dirs to
  `tools/widom_certificate.py` (the pair must share method, `X`, threshold — see ENERGY_GRIDS.md).
- `WidomEnergyGridThreshold 5000` (Kelvin): trials with `E_total >= 5000 K` contribute `W = 0`
  but stay in the denominator; the `count` column does not change (threshold-invariant support).
- Leave the keyword block out entirely (or `WidomEnergyGridMethod mc`) with
  `NumberOfProductionCycles 2000`: you get the production MC path, byte-identical to the
  untouched code (the surgical-OFF invariant, gate `tools/sweep_compare.sh`).
