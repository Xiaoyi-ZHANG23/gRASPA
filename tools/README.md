# tools/ — density-field convergence, cost, and adaptive cycling

Post-processing and orchestration for the 3D adsorbate **density grid**
(`ComputeDensityGrid`). These decide when a spatial density field ρ(r) is
*converged* (not just when scalar uptake is), measure the real GPU cost per field,
and run each MOF for **just enough cycles** to converge — no fixed-count waste.

Dependency-light: `numpy` only (matplotlib is imported lazily, and only if you ask
for a slice PNG). Every script has `--help` and a `--selftest`.

## The tools

| script | what it does |
|---|---|
| `gridio.py` | Read a `.cube`/`.vtk` density grid into a canonical `[x,y,z]` array. **Defaults to `.cube`** (see gotcha below). |
| `validate_grid.py` | Integrate a grid and check `∫ρ·dV == avg atom count` (÷ sites → molecules). Non-degeneracy stats; optional slice PNG. |
| `field_convergence.py` | Compare ≥2 **replicate** grids: continuous Tanimoto (DeepAPD criterion) + Jensen–Shannon. PASS iff worst-pair Tanimoto ≥ threshold (default 0.75). Flags empty/non-adsorbing grids. |
| `field_cost.py` | Parse a run's log → wall-time, GPU-hours, cycles, loading; append a row to a costs CSV. |
| `run_pilot.sh` | Fixed-cycle pilot: dispatch MOF×seed runs across GPUs (GPU-slot semaphore, no scheduler), log cost, gate convergence. |
| `cycle_map.sh` | Map Tanimoto vs production cycles (build a cost-vs-loading model). |
| `run_adaptive.py` | **Adaptive (dynamic) cycling — run each field to just-enough convergence.** |
| `run_widom_pair.py` | Replicate-pair **Widom energy grids** (`WidomEnergyGrid/`) with a quality gate; `--method mc` (default, MC sampling with staged cycle escalation) or `--method scan\|stratified` (the one-shot generators: `--trials X`, optional `--threshold-k`, escalation = rerun at 2X). Enforces the certificate preconditions from the `.grid` headers (same generator/X/θ, different seeds) and a preflight that the staged `CO2.def` is C-first. `--cert-support eads:K\|all\|deepestQ` (default `auto` = `eads:0` for `scan\|stratified`, `deepest20` for `mc`; `--cert-quantile Q` is the legacy spelling) is passed to the certificate and recorded in `widom.json` (`cert_support`, `cert_support_eads`, `cert_quantile`, `cert_support_voxels`, `cert_support_jaccard`, `cert_n_eff`); the sidecar's `se_rms_eads0_K` (rule `eads:0`), `se_rms_support_K` (rule `all`) and `se_rms_deepest20_K` are all collected. |
| `widom_certificate.py` | Widom-only convergence certificate for a replicate pair: `T_wd ≥ 0.98` and Boltzmann-weighted RMS `dF ≤ 250 K` on the certificate *support*, plus `n_eff` (recorded). Works for all generators (it skips `#` header lines). `T_wd` = the *unweighted* continuous Tanimoto of the well-depth field `max(0, −E_W)` on the support (`a·b/(a·a+b·b−a·b)`). **Support rule `--support`** (`support_mask()`, shared with the scan sidecar): `eads:K` (default `eads:0`) = the **adsorption-possible** voxels — `count > 0`, `meanW > 0` (writer placeholders `E_W = 0`/`betaF = 50` are unsupported), finite `E_W` **and `E_W ≤ K` Kelvin in both members** — the rule for `scan`/`stratified` grids; `E_ads = K` is a *certification* parameter (θ stays the generation one; re-choosable at zero GPU). `all` = every defined voxel (selectable); `deepestQ` (e.g. `deepest20`; `--quantile Q` is the old spelling) = the legacy quantile rule, kept **only for MC-generated grids** (`all` on MC grids pulls the binned repulsive shell into `T_wd`). The rule used is printed and returned (`support_rule`, `support_eads`), together with `support_jaccard` (Jaccard of the members' individual adsorption masks; reported, not gated); never compare numbers across rules. Pass `--temperature` = the run's `Temperature` (default 298). |
| `sweep_compare.sh` | **V0 surgical-OFF gate**: run the standard Examples with a reference and a candidate binary through `Examples/run_designated_folders.py` and require byte-identical outputs (empty diff manifest). Run it after every source change to gRASPA. |

## Adaptive cycling — `run_adaptive.py`

Instead of a fixed `NumberOfProductionCycles`, each MOF runs a replicate pair with a
high cycle **cap** while gRASPA flushes the *cumulative* density grid every
`--checkpoint` cycles (`DensityGridWriteEvery`). A monitor compares the two
replicates' live `.cube` grids and **stops both the moment they hold Tanimoto ≥
`--threshold` for `--stable` consecutive checkpoints**. This rides on the periodic
grid writes gRASPA already does — no gRASPA source change, no restart.

Because the runs are killed at convergence, gRASPA never prints its end-of-run
summary, so the runner **measures wall-time itself and reads loading from the
converged grid integral** (`--sites`: Xe=1, CO2=3). Non-adsorbing (empty-grid) MOFs
are detected and stopped early.

```bash
# one MOF
tools/run_adaptive.py --mof qmof-d475ee7 --uc "1 1 1" --gpus "0 1"

# a set (2 GPUs per MOF, len(gpus)//2 MOFs concurrent)
tools/run_adaptive.py --mof-list mofs.txt --gpus "0 1 2 3 4 5 6 7" \
    --checkpoint 200000 --max-cycles 8000000 --threshold 0.75 --sites 1
```
Writes `adaptive_convergence.csv` (status, Tanimoto, loading, converged-cycles,
GPU-h/field) and appends per-replicate cost rows to the costs CSV.

`mofs.txt` lines: `framework_name  nx ny nz` (`# comments` ok).

## Gotchas (learned the hard way — heed these)

- **Integrate the `.cube`, not the `.vtk`, for non-orthorhombic frameworks.** The
  `.vtk` STRUCTURED_POINTS geometry assumes an orthorhombic cell; its declared
  SPACING overstates the voxel volume by `|a||b||c| / V_cell`, so re-integrating a
  **triclinic** MOF's `.vtk` overcounts (measured +20% on a triclinic QMOF). The
  `.cube` voxel vectors are triclinic-correct. Density *values* are identical in both.
- **Independent replicates need distinct *nonzero* seeds — never pair `0` with `1`.**
  glibc `srand(0)` and `srand(1)` produce the identical stream, so `RandomSeed 0`
  and `1` are byte-identical runs.
- **Converged uptake ≠ converged field.** Scalar loading converges far sooner than
  ρ(r); always gate on the replicate field metric, never on uptake alone. Cycles to
  field-convergence rise with loading (empirically ≈ 0.012·loading million cycles).

## Per-voxel convergence map (`tools/widom_voxelmap.py`)

The pair certificate answers "is this MOF's field converged?"; `widom_voxelmap.py` answers
"*which voxels* are converged?" from a **single** scan/stratified run using the generator's
own `_BetaFSE.cube` error map. Per voxel it takes
`SE_K` (delta-method SE of betaF in Kelvin; `2.4054e7` = undefined), builds the
adsorption-possible mask `count>0 & meanW>0 & finite E_W & E_W <= E_ads` (`--eads`, default
0 K = the certificate's `eads:0` support), flags `converged = SE_K <= tau` on that mask
(`--tau`, default 250 K = the dF_K gate), and writes the Jensen bias correction
`betaF_corr = betaF - 0.5*(SE_K/T)^2` (`T` from the `ScanInfo` sidecar or `--temperature`).
Outputs, next to the source cubes and with the `_BetaF.cube` geometry copied verbatim:
`<base>_Converged.cube` (1/0 on the mask, sentinel elsewhere), `<base>_BetaFcorr.cube`
(50 sentinel kept) and `<base>_voxelmap.json` (`n_ads_voxels`, `frac_converged`,
`frac_converged_weighted` with the certificate's `exp(-clip(E_W,±6000)/T)` weight,
`median_SE_K`, `p90_SE_K`, `median_bias_K`, `tau`, `eads`, `T`). No output name contains
`.grid`; existing outputs are skipped unless `--force`. `--gate P` exits 0 iff
`frac_converged >= P` (for `run_widom_pair.py`); `--wave DIR` processes every
`DIR/<MOF>/s1|s999` (or `*_s<seed>`) with `DONE`, writes `DIR/voxelmap_summary.csv` and prints
min/median/max aggregates (`--run-glob`, `--csv` narrow/redirect).

```bash
tools/widom_voxelmap.py OUT/MOF/s1 --gate 0.95 && echo "voxel map converged"
tools/widom_voxelmap.py --wave OUT --seeds "1 999"
```

## Dataset manifest across re-run waves (`tools/widom_dataset_manifest.py`)

A base wave (`xe_stratified`, X = 256) is followed by re-run waves at higher X
(`xe_stratified_rerun512`, `co2_stratified_rerun4096`, ...) for the MOFs whose voxel map fell
short, so one MOF lives in several wave dirs. `widom_dataset_manifest.py --gas xe|co2 DIR...`
(dirs in priority order, base first; read-only) walks every `DIR/<MOF>/widom.json` plus both
seeds' `s1|s999/WidomEnergyGrid/System_0/*_voxelmap.json`, records every candidate in
`<gas>_stratified_candidates.csv` (long form, `voxelmap_complete`, `chosen`) and picks ONE
entry per MOF for `<gas>_stratified_manifest.csv`: highest `trials` (X) among candidates that
have **both** seeds' voxelmap, tie-break `passed=true`, then earlier dir; if no candidate has
both voxelmaps the converged columns are NaN. Manifest columns: `mof, gas, chosen_dir, X,
passed, T_wd, dF_K, cert_support, frac_converged_s1/_s999, frac_converged_weighted_min,
median_SE_K_max, n_ads_voxels (seed 1), converged95 (both seeds `frac_converged >= 0.95`,
`--p`), grid_path_s1/_s999 (the `*.grid.gz`), gpu_h`. Both CSVs go to `<first dir>/..` or `--out-dir`; the summary prints MOFs
total / certified / converged95 / both and lists the MOFs failing either (`--strict` exits 1
on any failure; `--selftest` runs a synthetic tree).

```bash
tools/widom_dataset_manifest.py --gas xe \
    <widom_root>/xe_stratified \
    <widom_root>/xe_stratified_rerun512
```
