#!/usr/bin/env python3
"""Build the per-MOF dataset manifest for a stratified Widom energy-grid wave.

Purpose
-------
A production wave (e.g. ``xe_stratified``, X = 256) is followed by one or more
re-run waves at higher X (``xe_stratified_rerun512``, ``..._rerun2048``, ...)
for the MOFs whose per-voxel convergence map (``tools/widom_voxelmap.py``) fell
short.  The same MOF therefore exists in several wave directories.  This tool
walks all of them, records EVERY candidate entry per MOF (long-form CSV), picks
ONE entry per MOF by a fixed rule, and writes the manifest the ML dataset is
assembled from: which ``.grid`` files to use, the pair certificate that covers
them, and the per-voxel convergence numbers.

Selection rule (per MOF, over every wave dir that contains it):
  1. keep only candidates that have BOTH seeds' ``*_voxelmap.json``;
     (if no candidate has both, fall back to all candidates and the converged
     columns are NaN — such a row is flagged ``voxelmap_complete=False``);
  2. highest ``trials`` (X) wins;
  3. tie-break: ``passed == true`` first;
  4. tie-break: earlier wave dir on the command line (priority order).

Inputs
------
``--gas xe|co2`` and one or more wave dirs in priority order (base wave first).
Each wave dir holds ``<MOF>/widom.json`` written by ``tools/run_widom_pair.py``
(fields used: ``trials, passed, cert_t_wd, cert_df_k, cert_support, gpu_h``)
and, per seed,
``<MOF>/s1|s999/WidomEnergyGrid/System_0/*_voxelmap.json`` written by
``tools/widom_voxelmap.py`` (fields used: ``frac_converged,
frac_converged_weighted, median_SE_K, n_ads_voxels``).  A voxelmap JSON may be
missing for a dir (the converged columns are then NaN for that candidate).
Entries without ``widom.json`` (still running) are skipped and counted.  Wave
dirs are only ever READ.

Outputs (written next to the wave dirs, i.e. ``<first wave dir>/..``, or under
``--out-dir``):
  ``<gas>_stratified_manifest.csv``   one row per MOF (the chosen entry):
      mof, gas, chosen_dir, X, passed, T_wd, dF_K, cert_support,
      frac_converged_s1, frac_converged_s999, frac_converged_weighted_min,
      median_SE_K_max, n_ads_voxels (seed-1 value; seed-999 if s1 is missing),
      converged95 (both seeds frac_converged >= --p, default 0.95),
      grid_path_s1, grid_path_s999 (the ``*.grid.gz`` under System_0; a plain
      ``*.grid`` only if no ``.gz`` exists), gpu_h
  ``<gas>_stratified_candidates.csv`` one row per (MOF, wave dir) with every
      candidate's numbers, ``voxelmap_complete`` and ``chosen``.
A summary is printed: MOFs total / certified (passed) / converged95 / both, and
the MOFs failing either test, plus GPU-h of the chosen entries and of all
candidates.  Exit status 0 always (the summary is informational); ``--strict``
exits 1 if any MOF fails either test.

Example
-------
  tools/widom_dataset_manifest.py --gas xe \\
      <widom_root>/xe_stratified \\
      <widom_root>/xe_stratified_rerun512
  # -> <widom_root>/xe_stratified_manifest.csv
  #    <widom_root>/xe_stratified_candidates.csv

  tools/widom_dataset_manifest.py --selftest      # synthetic tree in a tmpdir
"""

import argparse
import csv
import glob
import json
import math
import os
import sys
import tempfile

SEEDS = ("s1", "s999")
NAN = float("nan")

MANIFEST_COLS = [
    "mof", "gas", "chosen_dir", "X", "passed", "T_wd", "dF_K", "cert_support",
    "frac_converged_s1", "frac_converged_s999", "frac_converged_weighted_min",
    "median_SE_K_max", "n_ads_voxels", "converged95", "grid_path_s1", "grid_path_s999",
    "gpu_h",
]
CANDIDATE_COLS = [
    "mof", "gas", "dir", "dir_rank", "X", "passed", "T_wd", "dF_K", "cert_support",
    "frac_converged_s1", "frac_converged_s999",
    "frac_converged_weighted_s1", "frac_converged_weighted_s999",
    "median_SE_K_s1", "median_SE_K_s999", "n_ads_voxels_s1", "n_ads_voxels_s999",
    "voxelmap_complete", "converged95", "grid_path_s1", "grid_path_s999", "gpu_h", "chosen",
]


# ----------------------------------------------------------------------------- helpers
def _num(x):
    """float(x) or NaN for None/non-numeric."""
    try:
        v = float(x)
    except (TypeError, ValueError):
        return NAN
    return v


def _isnan(v):
    return isinstance(v, float) and math.isnan(v)


def _fmt(v):
    """CSV cell: NaN -> 'nan', bool -> True/False, floats untouched."""
    if v is None:
        return "nan"
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, float):
        if math.isnan(v):
            return "nan"
        if v.is_integer() and abs(v) < 1e15:
            return str(int(v))
        return repr(v)
    return v


def _load_json(path):
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, ValueError) as exc:  # a file being written by a live wave
        print(f"WARN unreadable JSON {path}: {exc}", file=sys.stderr)
        return None


def seed_paths(mof_dir, seed):
    """(voxelmap.json path or None, grid path or None) for one seed of one entry.

    ``.grid.gz`` is preferred over a plain ``.grid`` when both exist.  The dir is
    glob-escaped so a MOF name containing ``[ ] * ?`` cannot silently match nothing.
    """
    sysdir = glob.escape(os.path.join(mof_dir, seed, "WidomEnergyGrid", "System_0"))
    vm = sorted(glob.glob(os.path.join(sysdir, "*_voxelmap.json")))
    grids = sorted(glob.glob(os.path.join(sysdir, "*.grid.gz"))) or sorted(glob.glob(os.path.join(sysdir, "*.grid")))
    return (vm[0] if vm else None), (grids[0] if grids else None)


def read_candidate(gas, wave_dir, rank, mof):
    """One candidate row (dict) for <wave_dir>/<mof>, or None if widom.json is absent/unreadable."""
    mof_dir = os.path.join(wave_dir, mof)
    wpath = os.path.join(mof_dir, "widom.json")
    if not os.path.isfile(wpath):
        return None
    w = _load_json(wpath)
    if not isinstance(w, dict):
        return None
    row = {
        "mof": mof, "gas": gas, "dir": wave_dir, "dir_rank": rank,
        "X": _num(w.get("trials")),
        "passed": bool(w.get("passed", False)),
        "T_wd": _num(w.get("cert_t_wd")), "dF_K": _num(w.get("cert_df_k")),
        "cert_support": w.get("cert_support") if w.get("cert_support") is not None else "nan",
        "gpu_h": _num(w.get("gpu_h")),
    }
    complete = True
    for seed in SEEDS:
        vmp, gp = seed_paths(mof_dir, seed)
        row[f"grid_path_{seed}"] = gp if gp else "nan"
        st = _load_json(vmp) if vmp else None
        if not isinstance(st, dict):
            complete = False
            st = {}
        row[f"frac_converged_{seed}"] = _num(st.get("frac_converged"))
        row[f"frac_converged_weighted_{seed}"] = _num(st.get("frac_converged_weighted"))
        row[f"median_SE_K_{seed}"] = _num(st.get("median_SE_K"))
        row[f"n_ads_voxels_{seed}"] = _num(st.get("n_ads_voxels"))
    row["voxelmap_complete"] = complete
    row["chosen"] = False
    return row


def converged95(row, p):
    a, b = row["frac_converged_s1"], row["frac_converged_s999"]
    if _isnan(a) or _isnan(b):
        return False
    return a >= p and b >= p


def choose(cands):
    """Apply the selection rule to one MOF's candidate list; returns the chosen row."""
    pool = [c for c in cands if c["voxelmap_complete"]] or list(cands)

    def key(c):
        x = c["X"]
        return (-1.0 if _isnan(x) else x, 1 if c["passed"] else 0, -c["dir_rank"])

    return max(pool, key=key)


def collect(gas, wave_dirs):
    """Walk every wave dir; returns ({mof: [candidate rows]}, n_skipped_no_widom)."""
    by_mof, skipped = {}, 0
    for rank, wd in enumerate(wave_dirs):
        if not os.path.isdir(wd):
            sys.exit(f"ERROR: wave dir not found: {wd}")
        for name in sorted(os.listdir(wd)):
            if not os.path.isdir(os.path.join(wd, name)):
                continue
            row = read_candidate(gas, wd, rank, name)
            if row is None:
                skipped += 1
                continue
            by_mof.setdefault(name, []).append(row)
    return by_mof, skipped


def build(gas, wave_dirs, p=0.95):
    """Returns (manifest_rows, candidate_rows, summary dict)."""
    by_mof, skipped = collect(gas, wave_dirs)
    manifest, candidates = [], []
    for mof in sorted(by_mof):
        cands = by_mof[mof]
        for c in cands:
            c["converged95"] = converged95(c, p)
        best = choose(cands)
        best["chosen"] = True
        candidates.extend(cands)
        fw = [best["frac_converged_weighted_s1"], best["frac_converged_weighted_s999"]]
        se = [best["median_SE_K_s1"], best["median_SE_K_s999"]]
        n_ads = best["n_ads_voxels_s1"] if not _isnan(best["n_ads_voxels_s1"]) else best["n_ads_voxels_s999"]
        manifest.append({
            "mof": mof, "gas": gas, "chosen_dir": best["dir"], "X": best["X"],
            "passed": best["passed"], "T_wd": best["T_wd"], "dF_K": best["dF_K"],
            "cert_support": best["cert_support"],
            "frac_converged_s1": best["frac_converged_s1"],
            "frac_converged_s999": best["frac_converged_s999"],
            "frac_converged_weighted_min": NAN if any(_isnan(v) for v in fw) else min(fw),
            "median_SE_K_max": NAN if any(_isnan(v) for v in se) else max(se),
            "n_ads_voxels": n_ads, "converged95": best["converged95"],
            "grid_path_s1": best["grid_path_s1"], "grid_path_s999": best["grid_path_s999"],
            "gpu_h": best["gpu_h"],
        })
    n = len(manifest)
    cert = [m["mof"] for m in manifest if m["passed"]]
    conv = [m["mof"] for m in manifest if m["converged95"]]
    both = [m["mof"] for m in manifest if m["passed"] and m["converged95"]]
    per_dir = {wd: sum(1 for m in manifest if m["chosen_dir"] == wd) for wd in wave_dirs}
    summary = {
        "total": n, "certified": len(cert), "converged95": len(conv), "both": len(both),
        "skipped_no_widom_json": skipped, "chosen_per_dir": per_dir,
        "not_certified": [m["mof"] for m in manifest if not m["passed"]],
        "not_converged95": [m["mof"] for m in manifest if not m["converged95"]],
        "no_complete_voxelmap": [m["mof"] for m in manifest
                                 if _isnan(m["frac_converged_s1"]) or _isnan(m["frac_converged_s999"])],
        "gpu_h_chosen": sum(m["gpu_h"] for m in manifest if not _isnan(m["gpu_h"])),
        "gpu_h_all_candidates": sum(c["gpu_h"] for c in candidates if not _isnan(c["gpu_h"])),
        "p": p,
    }
    return manifest, candidates, summary


def write_csv(path, rows, cols):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: _fmt(r.get(k)) for k in cols})


def print_summary(s, manifest, wave_dirs):
    print(f"MOFs total {s['total']} / certified {s['certified']} / converged95 (p>={s['p']:g}) "
          f"{s['converged95']} / both {s['both']}")
    for wd in wave_dirs:
        print(f"  chosen from {wd}: {s['chosen_per_dir'][wd]}")
    if s["skipped_no_widom_json"]:
        print(f"  skipped (no/unreadable widom.json, still running?): {s['skipped_no_widom_json']}")
    if s["no_complete_voxelmap"]:
        print(f"  MOFs with no candidate having both voxelmaps (converged cols NaN): "
              f"{len(s['no_complete_voxelmap'])}")
    print(f"  GPU-h: chosen entries {s['gpu_h_chosen']:.2f}, all candidates {s['gpu_h_all_candidates']:.2f}")
    bym = {m["mof"]: m for m in manifest}
    if s["not_certified"]:
        print(f"NOT certified ({len(s['not_certified'])}):")
        for mof in s["not_certified"]:
            m = bym[mof]
            print(f"  {mof}  X={_fmt(m['X'])} T_wd={_fmt(m['T_wd'])} dF_K={_fmt(m['dF_K'])} ({m['chosen_dir']})")
    if s["not_converged95"]:
        print(f"NOT converged95 ({len(s['not_converged95'])}):")
        for mof in s["not_converged95"]:
            m = bym[mof]
            print(f"  {mof}  X={_fmt(m['X'])} frac s1={_fmt(m['frac_converged_s1'])} "
                  f"s999={_fmt(m['frac_converged_s999'])} ({m['chosen_dir']})")


# ----------------------------------------------------------------------------- selftest
def _mk_entry(root, wave, mof, X, passed, fracs, gpu_h=0.001, voxelmap=True):
    d = os.path.join(root, wave, mof)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "widom.json"), "w") as fh:
        json.dump({"mof": mof, "trials": X, "passed": passed, "cert_t_wd": 0.99, "cert_df_k": 50.0,
                   "cert_support": "eads:0", "gpu_h": gpu_h}, fh)
    for seed, frac in zip(SEEDS, fracs):
        sd = os.path.join(d, seed, "WidomEnergyGrid", "System_0")
        os.makedirs(sd, exist_ok=True)
        open(os.path.join(sd, "G_1_Xe.grid.gz"), "w").close()
        if voxelmap and frac is not None:
            with open(os.path.join(sd, "G_1_Xe_voxelmap.json"), "w") as fh:
                json.dump({"frac_converged": frac, "frac_converged_weighted": frac + 0.01,
                           "median_SE_K": 100.0 / (1 + X / 256), "n_ads_voxels": 4000}, fh)


def selftest():
    with tempfile.TemporaryDirectory() as root:
        base, rr = os.path.join(root, "xe_stratified"), os.path.join(root, "xe_stratified_rerun512")
        _mk_entry(root, "xe_stratified", "A", 256, True, (0.97, 0.96))         # fine in base
        _mk_entry(root, "xe_stratified", "B", 256, True, (0.90, 0.96))         # re-run, fixed
        _mk_entry(root, "xe_stratified_rerun512", "B", 512, True, (0.98, 0.97))
        _mk_entry(root, "xe_stratified", "C", 256, True, (0.93, 0.93))         # re-run w/o voxelmap -> base kept
        _mk_entry(root, "xe_stratified_rerun512", "C", 512, True, (None, None), voxelmap=False)
        _mk_entry(root, "xe_stratified", "D", 256, False, (0.99, 0.99))        # not certified
        _mk_entry(root, "xe_stratified", "E", 256, True, (None, None), voxelmap=False)  # no voxelmap anywhere
        os.makedirs(os.path.join(rr, "F"))                                     # running: no widom.json
        open(os.path.join(base, "widom_results.jsonl"), "w").close()           # non-dir entry
        _mk_entry(root, "xe_stratified", "G[1]", 256, True, (0.97, 0.96))      # glob metachars in MOF name
        _mk_entry(root, "xe_stratified", "H", 256, True, (0.97, 0.96))         # both .grid and .grid.gz present
        open(os.path.join(base, "H", "s1", "WidomEnergyGrid", "System_0", "G_1_Xe.grid"), "w").close()
        man, cand, s = build("xe", [base, rr])
        bym = {m["mof"]: m for m in man}
        assert s["total"] == 7 and len(cand) == 9, (s, len(cand))
        assert bym["G[1]"]["converged95"] and bym["G[1]"]["grid_path_s1"].endswith("G[1]/s1/WidomEnergyGrid/System_0/G_1_Xe.grid.gz")
        assert bym["H"]["grid_path_s1"].endswith(".grid.gz"), bym["H"]["grid_path_s1"]
        assert bym["B"]["chosen_dir"] == rr and bym["B"]["X"] == 512 and bym["B"]["converged95"]
        assert bym["C"]["chosen_dir"] == base and not bym["C"]["converged95"]
        assert bym["A"]["converged95"] and bym["A"]["chosen_dir"] == base
        assert not bym["D"]["passed"] and bym["D"]["converged95"]
        assert _isnan(bym["E"]["frac_converged_s1"]) and not bym["E"]["converged95"]
        assert bym["E"]["grid_path_s1"].endswith("G_1_Xe.grid.gz")
        assert s["certified"] == 6 and s["converged95"] == 5 and s["both"] == 4, s
        assert s["skipped_no_widom_json"] == 1 and s["no_complete_voxelmap"] == ["E"]
        assert s["chosen_per_dir"] == {base: 6, rr: 1}
        assert abs(bym["B"]["frac_converged_weighted_min"] - 0.98) < 1e-9
        assert sum(c["chosen"] for c in cand) == 7
        man2, cand2, _ = build("xe", [base, rr])                               # deterministic
        assert man2 == man and cand2 == cand
        out = os.path.join(root, "m.csv")
        write_csv(out, man, MANIFEST_COLS)
        with open(out) as fh:
            rows = list(csv.DictReader(fh))
        assert list(rows[0].keys()) == MANIFEST_COLS
        assert [r["mof"] for r in rows] == ["A", "B", "C", "D", "E", "G[1]", "H"]
        assert rows[4]["frac_converged_s1"] == "nan" and rows[1]["X"] == "512"
    print("selftest OK")


# ----------------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("wave_dirs", nargs="*", help="wave dirs in priority order (base wave first, then re-runs)")
    ap.add_argument("--gas", choices=("xe", "co2"), help="gas label (required unless --selftest)")
    ap.add_argument("--p", type=float, default=0.95, help="converged95 threshold on frac_converged (default 0.95)")
    ap.add_argument("--out-dir", default=None, help="output dir (default: parent of the first wave dir)")
    ap.add_argument("--strict", action="store_true", help="exit 1 if any MOF fails certification or converged95")
    ap.add_argument("--selftest", action="store_true", help="run the built-in synthetic test and exit")
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return 0
    if not a.gas or not a.wave_dirs:
        ap.error("--gas and at least one wave dir are required")
    wave_dirs = [os.path.abspath(d.rstrip("/")) for d in a.wave_dirs]
    out_dir = os.path.abspath(a.out_dir) if a.out_dir else os.path.dirname(wave_dirs[0])
    manifest, candidates, summary = build(a.gas, wave_dirs, a.p)
    mpath = os.path.join(out_dir, f"{a.gas}_stratified_manifest.csv")
    cpath = os.path.join(out_dir, f"{a.gas}_stratified_candidates.csv")
    write_csv(mpath, manifest, MANIFEST_COLS)
    write_csv(cpath, candidates, CANDIDATE_COLS)
    print_summary(summary, manifest, wave_dirs)
    print(f"wrote {mpath} ({len(manifest)} rows)")
    print(f"wrote {cpath} ({len(candidates)} rows)")
    if a.strict and summary["both"] != summary["total"]:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
