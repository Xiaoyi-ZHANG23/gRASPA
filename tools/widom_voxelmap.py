#!/usr/bin/env python3
"""Per-voxel convergence map for ONE one-shot (scan/stratified) Widom energy-grid run.

PURPOSE
  The replicate-pair certificate (widom_certificate.py) says whether a MOF's field is
  converged as a whole. This tool answers the per-voxel question from a SINGLE run, using
  the generator's own error map (_BetaFSE.cube):
  which adsorption-possible voxels are individually converged, what fraction that is, and
  what the first-order (Jensen) bias of betaF = -ln(mean W) is at each voxel.

  Per voxel v (values from the 9-col .grid and the two cubes; sentinel 2.4054e7 K =
  undefined SE, betaF sentinel 50 = no data):
    SE_K(v)       from _BetaFSE.cube  (T * SE_W / meanW, delta-method SE of betaF in Kelvin)
    ads mask      count > 0  &  meanW > 0  &  finite E_W  &  E_W <= E_ads   (E_ads: --eads, default 0 K
                  = the certificate's default 'eads:0' support: the attractive region)
    converged     ads mask  &  SE_K defined  &  SE_K <= tau                   (tau: --tau, default 250 K
                  = 0.85 kT at 298 K, the certificate's dF_K gate)
    betaF_corr    betaF - 0.5 * (SE_K/T)^2   wherever betaF and SE_K are defined (second-order
                  correction of E[-ln m_hat] = -ln m + Var(m_hat)/(2 m^2); in Kelvin the bias is
                  0.5 * SE_K^2 / T). betaF is copied unchanged where SE_K is undefined; the 50
                  sentinel is kept where betaF is a sentinel.
  T is read from the ScanInfo_*.txt sidecar ('temperature = <T> K') unless --temperature is given.

INPUTS
  RUN_DIR containing WidomEnergyGrid/System_0/ with exactly one file whose name contains '.grid'
  (gz ok; 9 columns x y z count meanW betaF E_W E_ewald_W minE), '<base>_BetaF.cube[.gz]',
  '<base>_BetaFSE.cube[.gz]' and (optionally) 'ScanInfo_*.txt'. Voxel order of the .grid rows and
  of the cube body (z fastest) is the same (write_data.h); the tool verifies it by comparing the
  .grid betaF with the cube betaF on every defined voxel and refuses (exit 2) on a mismatch.

OUTPUTS (next to the source cubes; NO output name ever contains '.grid'; skipped if present
unless --force; the .grid.gz sources are never modified)
  <base>_Converged.cube    1.0 converged / 0.0 not converged on the ads mask, 2.405449e+07 elsewhere
  <base>_BetaFcorr.cube    bias-corrected betaF (50 where betaF is the sentinel)
  <base>_voxelmap.json     n_ads_voxels, n_converged, frac_converged (unweighted),
                           frac_converged_weighted (Boltzmann weight exp(-clip(E_W, +-6000 K)/T),
                           the certificate's dF_K weight), median_SE_K, p90_SE_K, median_bias_K
                           (all three over the ads mask, defined-SE voxels), tau, eads, T, counts.
  Both cubes copy the _BetaF.cube header (same geometry lines, atom line and voxel count); only the
  second free-text title line is rewritten to name the quantity. The body uses the writer's exact
  layout (iz fastest, %14.6e, 6 per line, new line after every z-row), so line counts match the source.
  T: --temperature overrides the sidecar, but SE_K embeds the generator's T, so a differing override
  only warns; the idempotency check compares tau, eads AND the resolved T.

  --wave DIR  processes every DIR/<MOF>/<run> whose run dir OR MOF dir has a DONE file and whose name is
              's<seed>' or ends in '_s<seed>' (seeds from --seeds, default "1 999"; --run-glob
              narrows the run dirs, e.g. 'stratified_X1024_*'), writes DIR/voxelmap_summary.csv
              (one row per MOF per seed; --csv overrides the path) and prints aggregate stats.
  --gate P    single-run mode: exit 0 iff frac_converged >= P, else 1 (for run_widom_pair.py).
              Exit 2 = unreadable/inconsistent inputs.

EXAMPLES
  python3 tools/widom_voxelmap.py OUT/MOF/s1                              # one run, defaults
  python3 tools/widom_voxelmap.py OUT/MOF/s1 --tau 250 --eads 0 --gate 0.95 && echo converged
  python3 tools/widom_voxelmap.py --wave OUT --seeds "1 999"              # all DONE MOFs
  python3 tools/widom_voxelmap.py --wave <pilot_runs_dir> \\
          --run-glob 'stratified_X1024_th5000_s*' --csv vm_X1024.csv
"""
import argparse, csv, fnmatch, glob, gzip, json, os, re, statistics, sys
import numpy as np

SENTINEL_K = 24054485.7          # EMPTY_E_K = 2e7 K * 1.2027... (write_data.h:798), prints as 2.405449e+07
SENTINEL_MIN = 1.0e7             # any cube value >= this is treated as the undefined marker
BETAF_SENTINEL = 50.0            # EMPTY_BETAF (write_data.h:799)
ECLIP_K = 6000.0                 # Boltzmann-weight clip used by widom_certificate.py / the sidecar
DEFAULT_TAU = 250.0
DEFAULT_EADS = 0.0
OUT_SUFFIXES = ("_Converged.cube", "_BetaFcorr.cube", "_voxelmap.json")


# ----------------------------------------------------------------------------- I/O helpers
def _open(path):
    return gzip.open(path, "rt", errors="replace") if path.endswith(".gz") else open(path, "rt", errors="replace")


def locate(rundir):
    """Return dict with grid path, base name, BetaF/BetaFSE cube paths, sidecar path (or None)."""
    gd = os.path.join(rundir, "WidomEnergyGrid", "System_0")
    if not os.path.isdir(gd):
        raise FileNotFoundError(f"{gd}: no WidomEnergyGrid/System_0 directory")
    files = sorted(os.listdir(gd))
    grids = [f for f in files if ".grid" in f]
    if len(grids) != 1:
        raise FileNotFoundError(f"{gd}: expected exactly one '.grid' file, found {grids}")
    grid = grids[0]
    base = grid[: grid.index(".grid")]

    def cube(suffix):
        for cand in (f"{base}{suffix}.cube", f"{base}{suffix}.cube.gz"):
            if cand in files:
                return os.path.join(gd, cand)
        raise FileNotFoundError(f"{gd}: missing {base}{suffix}.cube[.gz]")

    side = [f for f in files if f.startswith("ScanInfo") and f.endswith(".txt")]
    return {
        "dir": gd, "grid": os.path.join(gd, grid), "base": base,
        "betaf": cube("_BetaF"), "betafse": cube("_BetaFSE"),
        "sidecar": os.path.join(gd, side[0]) if side else None,
    }


def read_grid(path):
    """9-col .grid -> (count, meanW, betaF, E_W) float arrays ('?' -> NaN), plus header dict."""
    rows, hdr = [], {}
    with _open(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                m = re.search(r"generator=(\S+)\s+method=(\S+)\s+X=(\d+)\s+scheme=(\S+)\s+seed=(\d+)\s+thresholdK=(\S+)", ln)
                if m:
                    hdr = {"generator": m.group(1), "method": m.group(2), "X": int(m.group(3)),
                           "scheme": m.group(4), "seed": int(m.group(5)), "thresholdK": m.group(6)}
                continue
            c = ln.split()
            if len(c) >= 9:
                rows.append([float(x) if x != "?" else np.nan for x in c[3:7]])
    a = np.asarray(rows, dtype=np.float64)
    if a.size == 0:
        raise ValueError(f"{path}: no data rows")
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3], hdr


def read_cube(path):
    """Gaussian cube -> (header_lines[list[str]], values[np.ndarray], dims(nx,ny,nz))."""
    with _open(path) as fh:
        lines = fh.read().splitlines()
    natoms = abs(int(float(lines[2].split()[0])))
    nx, ny, nz = (int(lines[i].split()[0]) for i in (3, 4, 5))
    nhead = 6 + natoms
    header = lines[:nhead]
    vals = np.fromstring(" ".join(lines[nhead:]), sep=" ")
    n = nx * ny * nz
    if vals.size != n:
        raise ValueError(f"{path}: expected {n} values, got {vals.size}")
    return header, vals, (nx, ny, nz)


def write_cube(path, header, title2, vals, nz):
    """Write a cube with the given header lines (line index 1 replaced by title2) in the gRASPA writer's
    body layout: values in ix,iy,iz order (iz fastest), %14.6e, 6 per line, and a NEW LINE AT THE END OF
    EVERY z-row of nz values (write_data.h:885-907, the Gaussian cube convention) so the file is
    line-for-line comparable with the source cube. Refuses any path containing '.grid'."""
    if ".grid" in os.path.basename(path):
        raise ValueError(f"refusing to write {path}: output names must not contain '.grid'")
    hdr = list(header)
    hdr[1] = title2
    v = np.asarray(vals, dtype=np.float64)
    if nz <= 0 or v.size % nz:
        raise ValueError(f"{path}: {v.size} values are not a multiple of nz={nz}")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        fh.write("\n".join(hdr) + "\n")
        for r in range(0, v.size, nz):
            row = v[r:r + nz]
            for i in range(0, nz, 6):
                fh.write("".join(f"{x:14.6e}" for x in row[i:i + 6]) + "\n")
    os.replace(tmp, path)


def sidecar_temperature(path):
    if not path or not os.path.isfile(path):
        return None
    with open(path, errors="replace") as fh:
        for ln in fh:
            m = re.search(r"temperature\s*=\s*([-+0-9.eE]+)\s*K", ln)
            if m:
                return float(m.group(1))
    return None


# ----------------------------------------------------------------------------- core
def compute(rundir, tau=DEFAULT_TAU, eads=DEFAULT_EADS, temperature=None, write=True, force=False, quiet=False):
    """Compute the voxel map for one run dir. Returns the stats dict (also written as JSON).
    If the three outputs exist and not force, the stored JSON is returned without recomputation."""
    loc = locate(rundir)
    outs = {s: os.path.join(loc["dir"], loc["base"] + s) for s in OUT_SUFFIXES}
    jpath = outs["_voxelmap.json"]

    # T is resolved FIRST so the idempotency check always compares it (a JSON written under an explicit
    # --temperature must not be reused silently under the sidecar's T, and vice versa).
    T_side = sidecar_temperature(loc["sidecar"])
    T = temperature if temperature is not None else T_side
    if T is None:
        T = 298.0
        print(f"WARNING {rundir}: no sidecar temperature and no --temperature; assuming 298 K", file=sys.stderr)
    elif temperature is not None and T_side is not None and abs(T_side - temperature) > 1e-6:
        # SE_K = T_run * SE_W/m carries the generator's T: (SE_K/T)^2 is Var(m_hat)/m^2 only for T = T_run.
        print(f"WARNING {rundir}: --temperature {temperature:g} K differs from the run's sidecar temperature "
              f"{T_side:g} K; SE_K was generated at {T_side:g} K, so the bias correction and Boltzmann "
              f"weights are only consistent at that T", file=sys.stderr)

    if write and not force and all(os.path.isfile(p) for p in outs.values()):
        with open(jpath) as fh:
            st = json.load(fh)
        if abs(st.get("tau", -1) - tau) < 1e-9 and abs(st.get("eads", 1e99) - eads) < 1e-9 \
                and abs(st.get("T", -1) - T) < 1e-9:
            if not quiet:
                print(f"[skip] {rundir}: outputs exist (use --force to recompute)")
            st["skipped"] = True
            return st
        if not quiet:
            print(f"[recompute] {rundir}: existing outputs used different tau/eads/T")

    count, meanW, betaF_g, E_W, hdr = read_grid(loc["grid"])
    header, betaF, dims = read_cube(loc["betaf"])
    _, se, dims_se = read_cube(loc["betafse"])
    n = betaF.size
    if count.size != n or dims_se != dims:
        raise ValueError(f"{rundir}: voxel count mismatch grid={count.size} BetaF={n} BetaFSE={se.size}")

    # order check: grid betaF vs cube betaF on defined voxels (both 6 significant digits)
    defined = (count > 0) & (meanW > 0) & np.isfinite(betaF_g)
    if defined.any():
        rel = np.abs(betaF_g[defined] - betaF[defined]) / np.maximum(1.0, np.abs(betaF[defined]))
        if rel.max() > 1e-4:
            raise ValueError(f"{rundir}: .grid and _BetaF.cube disagree (max rel {rel.max():.3g}); voxel order?")

    se_def = np.isfinite(se) & (se < SENTINEL_MIN) & (se >= 0)
    ads = (count > 0) & (meanW > 0) & np.isfinite(E_W) & (E_W <= eads)
    conv = ads & se_def & (se <= tau)

    # bias-corrected betaF
    betaf_def = np.isfinite(betaF) & (betaF != BETAF_SENTINEL) & (count > 0) & (meanW > 0)
    corr = betaF.copy()
    both = betaf_def & se_def
    corr[both] = betaF[both] - 0.5 * (se[both] / T) ** 2
    corr[~betaf_def] = BETAF_SENTINEL

    convcube = np.full(n, SENTINEL_K)
    convcube[ads] = 0.0
    convcube[conv] = 1.0

    n_ads = int(ads.sum())
    n_conv = int(conv.sum())
    w = np.exp(-np.clip(E_W[ads], -ECLIP_K, ECLIP_K) / T) if n_ads else np.zeros(0)
    sw = float(w.sum())
    frac = n_conv / n_ads if n_ads else float("nan")
    frac_w = float((w * conv[ads]).sum() / sw) if sw > 0 else float("nan")
    se_ads = se[ads & se_def]
    bias_K = 0.5 * se_ads ** 2 / T
    st = {
        "run_dir": os.path.abspath(rundir),
        "base": loc["base"],
        "method": hdr.get("method"), "X": hdr.get("X"), "seed": hdr.get("seed"),
        "thresholdK": hdr.get("thresholdK"), "dims": list(dims),
        "n_voxels": int(n),
        "n_defined": int(((count > 0) & (meanW > 0)).sum()),
        "n_ads_voxels": n_ads,
        "n_converged": n_conv,
        "n_undefined_se_on_mask": int((ads & ~se_def).sum()),
        "frac_converged": frac,
        "frac_converged_weighted": frac_w,
        "n_eff_weight": float(sw ** 2 / (w ** 2).sum()) if sw > 0 else float("nan"),
        "median_SE_K": float(np.median(se_ads)) if se_ads.size else float("nan"),
        "p90_SE_K": float(np.percentile(se_ads, 90)) if se_ads.size else float("nan"),
        "median_bias_K": float(np.median(bias_K)) if bias_K.size else float("nan"),
        "max_bias_K": float(bias_K.max()) if bias_K.size else float("nan"),
        "tau": float(tau), "eads": float(eads), "T": float(T),
        "outputs": {k: os.path.basename(v) for k, v in outs.items()} if write else {},
    }
    if write:
        write_cube(outs["_Converged.cube"], header,
                   f"per-voxel convergence flag: 1 = SE_K <= {tau:g} K on the adsorption-possible mask "
                   f"(count>0, meanW>0, E_W <= {eads:g} K), 0 = not converged on the mask, "
                   f"{SENTINEL_K:.6e} = outside the mask (widom_voxelmap.py)", convcube, dims[2])
        write_cube(outs["_BetaFcorr.cube"], header,
                   f"bias-corrected betaF = betaF - 0.5*(SE_K/T)^2, T = {T:g} K [dimensionless]; "
                   f"{BETAF_SENTINEL:g} where betaF is undefined (widom_voxelmap.py)", corr, dims[2])
        tmp = jpath + ".tmp"
        with open(tmp, "w") as fh:
            json.dump(st, fh, indent=1)
        os.replace(tmp, jpath)
    return st


def fmt_line(st):
    return (f"{st.get('method')} X={st.get('X')} seed={st.get('seed')}: ads={st['n_ads_voxels']} "
            f"conv={st['n_converged']} frac={st['frac_converged']:.4f} frac_w={st['frac_converged_weighted']:.4f} "
            f"medSE={st['median_SE_K']:.1f}K p90SE={st['p90_SE_K']:.1f}K medBias={st['median_bias_K']:.2f}K "
            f"(tau={st['tau']:g} eads={st['eads']:g} T={st['T']:g})")


# ----------------------------------------------------------------------------- wave
CSV_COLS = ["mof", "run", "seed", "method", "X", "n_voxels", "n_defined", "n_ads_voxels", "n_converged",
            "frac_converged", "frac_converged_weighted", "median_SE_K", "p90_SE_K", "median_bias_K",
            "tau", "eads", "T"]


def wave(root, seeds, run_glob, csv_path, **kw):
    seeds = {int(s) for s in seeds}
    rows, skipped = [], 0
    for mof in sorted(os.listdir(root)):
        mdir = os.path.join(root, mof)
        if not os.path.isdir(mdir):
            continue
        for run in sorted(os.listdir(mdir)):
            rdir = os.path.join(mdir, run)
            m = re.fullmatch(r"(?:.*_)?s(\d+)", run)
            if not m or not os.path.isdir(rdir) or not (os.path.isfile(os.path.join(rdir, "DONE")) or os.path.isfile(os.path.join(os.path.dirname(rdir.rstrip("/")), "DONE"))):  # DONE in run dir or its MOF dir (run_widom_pair writes <MOF>/DONE)
                continue
            if int(m.group(1)) not in seeds or (run_glob and not fnmatch.fnmatch(run, run_glob)):
                continue
            try:
                st = compute(rdir, **kw)
            except (FileNotFoundError, ValueError) as e:
                print(f"ERROR {rdir}: {e}", file=sys.stderr)
                skipped += 1
                continue
            print(f"{mof}/{run}  {fmt_line(st)}")
            row = {c: st.get(c) for c in CSV_COLS}
            # header-less (mc) grids store seed = None in the JSON, so fall back to the run-dir name explicitly
            row.update(mof=mof, run=run, seed=st["seed"] if st.get("seed") is not None else int(m.group(1)))
            rows.append(row)
    if not rows:
        print("no DONE runs found", file=sys.stderr)
        return rows
    with open(csv_path, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=CSV_COLS)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})

    def agg(key):
        v = [r[key] for r in rows if r[key] == r[key]]
        return (f"min {min(v):.4g}  median {statistics.median(v):.4g}  max {max(v):.4g}" if v else "n/a")
    print(f"\n=== wave {root}: {len(rows)} runs ({len({r['mof'] for r in rows})} MOFs), {skipped} errors -> {csv_path}")
    for key in ("frac_converged", "frac_converged_weighted", "median_SE_K", "p90_SE_K", "median_bias_K", "n_ads_voxels"):
        print(f"  {key:26s} {agg(key)}")
    return rows


# ----------------------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog="See the module docstring for definitions and examples.")
    ap.add_argument("run_dir", nargs="?", help="one one-shot run dir (contains WidomEnergyGrid/System_0)")
    ap.add_argument("--wave", metavar="DIR", help="process every DIR/<MOF>/<run> with DONE (see docstring)")
    ap.add_argument("--seeds", default="1 999", help='wave: seeds to include (default "1 999")')
    ap.add_argument("--run-glob", default=None, help="wave: fnmatch pattern on run-dir names, e.g. 'stratified_X1024_*'")
    ap.add_argument("--csv", default=None, help="wave: summary CSV path (default DIR/voxelmap_summary.csv)")
    ap.add_argument("--tau", type=float, default=DEFAULT_TAU, help="per-voxel SE_K tolerance [K] (default 250)")
    ap.add_argument("--eads", type=float, default=DEFAULT_EADS, help="adsorption-possible cutoff E_W <= E_ads [K] (default 0)")
    ap.add_argument("--temperature", type=float, default=None, help="T [K]; default = sidecar 'temperature =' line")
    ap.add_argument("--gate", type=float, default=None, metavar="P", help="single run: exit 0 iff frac_converged >= P")
    ap.add_argument("--force", action="store_true", help="recompute even if outputs exist")
    ap.add_argument("--no-write", action="store_true", help="compute and print only; write nothing")
    a = ap.parse_args(argv)
    if bool(a.run_dir) == bool(a.wave):
        ap.error("give exactly one of RUN_DIR or --wave DIR")
    kw = dict(tau=a.tau, eads=a.eads, temperature=a.temperature, write=not a.no_write, force=a.force)

    if a.wave:
        rows = wave(a.wave, a.seeds.split(), a.run_glob, a.csv or os.path.join(a.wave, "voxelmap_summary.csv"), **kw)
        if a.gate is not None and rows:
            n_ok = sum(1 for r in rows if r["frac_converged"] >= a.gate)
            print(f"  gate P={a.gate:g}: {n_ok}/{len(rows)} runs pass")
        return 0 if rows else 2

    try:
        st = compute(a.run_dir, **kw)
    except (FileNotFoundError, ValueError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2
    print(fmt_line(st))
    if a.gate is not None:
        ok = st["frac_converged"] == st["frac_converged"] and st["frac_converged"] >= a.gate
        print(f"gate P={a.gate:g}: {'PASS' if ok else 'FAIL'} (frac_converged={st['frac_converged']:.4f})")
        return 0 if ok else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
