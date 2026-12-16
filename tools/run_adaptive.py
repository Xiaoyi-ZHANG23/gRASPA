#!/usr/bin/env python3
"""run_adaptive.py — gRASPA density fields with DYNAMIC (adaptive) cycles.

Instead of a fixed NumberOfProductionCycles, each MOF runs a replicate pair with a
high cycle CAP while gRASPA flushes the *cumulative* density grid every --checkpoint
cycles (DensityGridWriteEvery). A monitor compares the two replicates' live .cube
grids (continuous Tanimoto, triclinic-correct) and STOPS both as soon as they agree
(>= --threshold for --stable consecutive checks). Each field therefore runs for
just-enough cycles — no fixed-count waste — and falls back to the cap if it never
converges. Non-adsorbing (empty-grid) MOFs are detected and stopped early.

Convergence rule:
  * a passing check counts only when BOTH replicas have written a NEW checkpoint since the last counted
    check, so --stable 2 means two different checkpoint pairs. Before, every poll counted, and one
    checkpoint read twice (poll 20 s, checkpoint minutes apart) gave "stable=2/2".
    --count-repeat-polls reproduces the old counting.
  * the certified pair is the pair kept on disk: its snapshot counts and Tanimoto are re-read after the
    runs stop and written to <out>/adaptive_certified.csv.
  * each check reads density and snapshot count from one private copy of the cube (before: two reads of the
    live file, so a flush in between could pair old data with a new count).
  * a simulator that exits non-zero, exits below the cap, or leaves no readable final grid is a FAILURE:
    no cost row, a line in <out>/adaptive_failures.csv, status FAILED, and exit code 1 of this script.

Why this works: the replicate-Tanimoto convergence criterion is evaluated live off
the checkpoints gRASPA already writes; killing a process just means we keep the last
good cumulative grid, which IS the converged field.

Examples:
  run_adaptive.py --mof qmof-d475ee7 --uc "1 1 1"
  run_adaptive.py --mof-list /home/nvidia/Smoke_Test/pilot_mofs.txt --gpus "0 1 2 3 4 5 6 7"
  run_adaptive.py --mof qmof-b334eed --uc "3 3 3" --checkpoint 200000 --max-cycles 6000000
  run_adaptive.py --mof-list ... --dry-run
"""
from __future__ import annotations
import argparse, datetime, os, re, shutil, subprocess, sys, threading, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from gridio import load_grid, find_grid
import field_cost

_FAIL_LOCK = threading.Lock()                  # serialises appends to adaptive_failures.csv / adaptive_certified.csv
_READ_CACHE = {}                               # run_dir -> ((mtime_ns, size), density, snapshots) of the last cube read
NVHPC = os.environ.get("NVHPC", "/opt/nvidia/hpc_sdk/Linux_x86_64/24.5")
LIBS = f"{NVHPC}/compilers/lib:{NVHPC}/cuda/lib64:{NVHPC}/math_libs/lib64"


def sh_env(gpu):
    e = dict(os.environ)
    e["LD_LIBRARY_PATH"] = LIBS + ":" + e.get("LD_LIBRARY_PATH", "")
    e["CUDA_VISIBLE_DEVICES"] = str(gpu)
    return e


def stage(run_dir, input_dir, cif_dir, name, uc, seed, init, prod, sample, checkpoint, extra_subs=None):
    os.makedirs(run_dir, exist_ok=True)
    for f in os.listdir(input_dir):
        if f.endswith(".def") or f == "simulation.input":
            shutil.copy(os.path.join(input_dir, f), run_dir)
    shutil.copy(os.path.join(cif_dir, f"{name}.cif"), run_dir)
    p = os.path.join(run_dir, "simulation.input")
    txt = open(p).read()
    subs = {
        r"^FrameworkName .*": f"FrameworkName {name}",
        r"^UnitCells .*": f"UnitCells 0 {uc}",
        r"^RandomSeed .*": f"RandomSeed  {seed}",
        r"^NumberOfInitializationCycles .*": f"NumberOfInitializationCycles {init}",
        r"^NumberOfProductionCycles .*": f"NumberOfProductionCycles     {prod}",
        r"^DensityGridSampleEvery .*": f"DensityGridSampleEvery   {sample}",
        r"^DensityGridWriteEvery .*": f"DensityGridWriteEvery    {checkpoint}",
    }
    if extra_subs:
        subs.update(extra_subs)
    for pat, rep in subs.items():
        txt = re.sub(pat, rep, txt, flags=re.MULTILINE)
    open(p, "w").write(txt)


def cube_snapshots(path):
    try:
        with open(path) as fh:
            fh.readline(); line2 = fh.readline()
        m = re.search(r"(\d+)\s+snapshots", line2)
        return int(m.group(1)) if m else None
    except Exception:
        return None


def read_grid_safe(run_dir, keep=None):
    """Return (density, snapshots) or (None, None) if the checkpoint isn't readable yet.

    keep (dict, optional): when the snapshot count of a COMPLETE checkpoint changes, copy the cube to
    <cube>.lastgood (copy re-validated before it replaces the previous one), so a replica that is killed
    while gRASPA overwrites its cube at the next flush can be restored (restore_lastgood)."""
    tmp = None
    try:
        g = find_grid(run_dir)
        if not g or not os.path.exists(g):
            return None, None
        # Density AND snapshot count come from ONE private copy of the cube. Before, the data and the
        # header count were two separate reads of the live file, so a flush between them paired old data with the new
        # count. An unchanged file (same mtime and size) is not parsed again.
        st = os.stat(g); sig = (st.st_mtime_ns, st.st_size)
        c = _READ_CACHE.get(run_dir)
        if c is not None and c[0] == sig:
            return c[1], c[2]
        tmp = g + ".read.tmp"
        shutil.copyfile(g, tmp)
        st2 = os.stat(g)
        if (st2.st_mtime_ns, st2.st_size) != sig:   # gRASPA wrote while we copied: try again at the next poll
            os.remove(tmp); return None, None
        dens, _vv, _m = load_grid(tmp)        # raises if the copy is a cube caught mid-write (bad value count)
        snap = cube_snapshots(tmp)
        if keep is not None and snap is not None and keep.get(run_dir) != snap:
            os.replace(tmp, g + ".lastgood"); keep[run_dir] = snap
        else:
            os.remove(tmp)
        _READ_CACHE[run_dir] = (sig, dens, snap)
        return dens, snap
    except Exception:
        if tmp and os.path.exists(tmp):
            try: os.remove(tmp)
            except OSError: pass
        return None, None


def restore_lastgood(run_dir, log, name, want=None):
    """After the runs are stopped: if the live cube is truncated/unreadable, put back the last complete
    checkpoint saved by read_grid_safe(keep=...); always remove the .lastgood copy afterwards.

    want (int, optional): snapshot count of the CERTIFIED checkpoint. A replica can flush one
    more checkpoint between the certifying poll and the kill, so the live cube may be complete but newer than
    the certified one. If so, the .lastgood copy (which holds exactly `want` snapshots) replaces it, so the pair
    kept on disk is the pair that was certified. Returns the snapshot count of the cube kept (None if unreadable)."""
    g = find_grid(run_dir)
    if not g:
        return None
    lg = g + ".lastgood"
    try:
        load_grid(g); ok = True
    except Exception:
        ok = False
    if not ok and os.path.exists(lg):
        os.replace(lg, g)
        log(f"[{name}] {os.path.basename(run_dir)}: live grid truncated (stopped mid-flush) -> restored last complete checkpoint ({cube_snapshots(g)} snapshots)")
    elif not ok:
        log(f"[{name}] {os.path.basename(run_dir)}: WARNING live grid unreadable and no .lastgood copy")
    elif want is not None and cube_snapshots(g) != want and os.path.exists(lg) and cube_snapshots(lg) == want:
        newer = cube_snapshots(g)
        os.replace(lg, g)
        log(f"[{name}] {os.path.basename(run_dir)}: live grid moved on to {newer} snapshots after certification -> restored the certified checkpoint ({want} snapshots)")
    if os.path.exists(lg):
        os.remove(lg)
    try:
        load_grid(g)
        return cube_snapshots(g)
    except Exception:
        return None


def tanimoto(a, b):
    a = a.ravel(); b = b.ravel(); ab = float(np.dot(a, b))
    d = float(np.dot(a, a) + np.dot(b, b) - ab)
    return (ab / d) if d > 0 else (1.0 if ab == 0 else 0.0)


def grid_loading(run_dir, sites):
    """Loading (molecules) from the converged grid integral — gRASPA's own summary is
    absent because we kill the run at convergence, so we read it off the density field."""
    try:
        dens, vv, _ = load_grid(find_grid(run_dir))
        return float(dens.sum() * vv) / sites
    except Exception:
        return None


def run_field(name, uc, gpus, cfg, log):
    """Run one MOF's replicate pair adaptively on two GPUs. Returns a result dict."""
    sa, sb = cfg["seeds"]
    base = os.path.join(cfg["out"], name)
    dirs = {sa: f"{base}/s{sa}", sb: f"{base}/s{sb}"}
    procs = {}
    extra = None
    if cfg.get("spacing"):
        import prescreen as _ps
        cell = _ps.read_cif_cell(os.path.join(cfg["cif_dir"], name + ".cif"))
        reps = [int(x) for x in uc.split()]
        # RASPA2 MakeGrid dimensioning: N = int(size/spacing), bumped odd (per axis of the supercell)
        dims = []
        for L, r in zip(cell[:3], reps):
            n = int((L * r) / cfg["spacing"]);  n += (n % 2 == 0);  dims.append(max(n, 5))
        extra = {r"^DensityGridPoints .*": f"DensityGridPoints        {dims[0]} {dims[1]} {dims[2]}"}
    for seed, gpu in ((sa, gpus[0]), (sb, gpus[1])):
        shutil.rmtree(dirs[seed], ignore_errors=True)
        stage(dirs[seed], cfg["input_dir"], cfg["cif_dir"], name, uc, seed,
              cfg["init"], cfg["max_cycles"], cfg["sample"], cfg["checkpoint"], extra_subs=extra)
        procs[seed] = subprocess.Popen(
            [cfg["bin"]], cwd=dirs[seed], env=sh_env(gpu),
            stdout=open(f"{dirs[seed]}/output.txt", "w"),
            stderr=open(f"{dirs[seed]}/run_stderr.txt", "w"))
    log(f"[{name}] launched seeds {sa}/{sb} on GPU {gpus[0]}/{gpus[1]} (cap {cfg['max_cycles']:,})")
    t0 = time.time()

    stable = 0; converged = False; final_tan = None; conv_snap = None; empty = False
    failed = None                              # reason: this pair must NOT be recorded as a result (no cost rows)
    counted = (0, 0)                           # snapshot counts of the last pair that counted towards `stable`
    cert = None                                # (snapshots a, snapshots b, Tanimoto) of the certified pair
    keep = {}                                  # last complete checkpoint per replica (see read_grid_safe)
    while True:
        time.sleep(cfg["poll"])
        rcs = {s: p.poll() for s, p in procs.items()}
        bad = {s: c for s, c in rcs.items() if c not in (None, 0)}
        if bad:                            # a simulator died: never a "cap"
            failed = "simulator exit code " + ", ".join(f"s{s}={c}" for s, c in bad.items())
            log(f"[{name}] FAILED: {failed}")
            break
        alive = {s: (c is None) for s, c in rcs.items()}
        da, na = read_grid_safe(dirs[sa], keep); db, nb = read_grid_safe(dirs[sb], keep)
        if da is not None and db is not None and da.shape == db.shape:
            if da.sum() <= 1e-9 and db.sum() <= 1e-9 and min(na or 0, nb or 0) >= cfg["min_snap"]:
                empty = True
                log(f"[{name}] EMPTY grid after {na}/{nb} snapshots -> non-adsorbing, stopping")
                break
            t = tanimoto(da, db)
            # A pass counts only when it is a NEW checkpoint on BOTH replicas (before, every poll
            # counted, so re-reading one checkpoint twice gave stable=2/2), and only when both
            # cubes of this pair are saved as .lastgood, so the certified pair can be kept on disk.
            known = na is not None and nb is not None
            saved = known and keep.get(dirs[sa]) == na and keep.get(dirs[sb]) == nb
            note = ""
            if t < cfg["threshold"]:
                stable = 0
            elif cfg.get("count_repeat_polls"):
                stable += 1; counted = (na, nb)
            elif saved and (stable == 0 or (na > counted[0] and nb > counted[1])):
                stable += 1; counted = (na, nb)
            else:
                note = "  (not counted: " + ("snapshot count unreadable" if not known else
                                               "checkpoint copy pending" if not saved else
                                               "no new checkpoint on both replicas") + ")"
            log(f"[{name}] snaps {na}/{nb}  Tanimoto={t:.3f}  stable={stable}/{cfg['stable']}{note}")
            if stable >= cfg["stable"]:
                converged = True; final_tan = t; conv_snap = min(na or 0, nb or 0)
                cert = (na, nb, t) if saved else None
                break
        if not any(alive.values()):        # both exited with code 0: the cap, if the final grids say so
            want = cfg["max_cycles"] // cfg["sample"]
            if da is None or db is None or da.shape != db.shape or not na or not nb:
                failed = "both simulators exited but a final grid is missing, unreadable or has no snapshot count"
            elif min(na, nb) < 0.99 * want:
                failed = f"both simulators exited with {na}/{nb} snapshots, below the cap ({want})"
            else:
                final_tan = tanimoto(da, db); conv_snap = min(na, nb)
            log(f"[{name}] " + (f"FAILED: {failed}" if failed else f"both runs reached cap; Tanimoto={final_tan}"))
            break

    wall = time.time() - t0
    for s, p in procs.items():
        if p.poll() is None:
            p.terminate()
            try: p.wait(timeout=30)
            except subprocess.TimeoutExpired: p.kill()
    kept = {}
    for seed in (sa, sb): _READ_CACHE.pop(dirs[seed], None)   # everything below is read from disk again
    for seed, want in zip((sa, sb), cert[:2] if cert else (None, None)):   # a replica stopped mid-flush leaves a truncated cube
        kept[seed] = restore_lastgood(dirs[seed], log, name, want)
    if converged and cert:                      # the pair on disk must be the certified pair, snapshot for snapshot
        ga, _ = read_grid_safe(dirs[sa]); gb, _ = read_grid_safe(dirs[sb])
        t_kept = tanimoto(ga, gb) if ga is not None and gb is not None and ga.shape == gb.shape else None
        if (kept[sa], kept[sb]) != cert[:2] or t_kept is None or abs(t_kept - cert[2]) > 1e-9:
            failed = (f"certified pair {cert[0]}/{cert[1]} (Tanimoto {cert[2]:.4f}) is not the pair on disk "
                      f"({kept[sa]}/{kept[sb]}, Tanimoto {t_kept})")
            converged = False
            log(f"[{name}] FAILED: {failed}")
        else:
            log(f"[{name}] certified pair kept on disk: snapshots {cert[0]}/{cert[1]}, Tanimoto {t_kept:.6f}")
    elif not failed and not empty and (kept[sa] is None or kept[sb] is None):
        failed = "a final grid is unreadable after the runs stopped"
        log(f"[{name}] FAILED: {failed}")
    for seed in (sa, sb): _READ_CACHE.pop(dirs[seed], None)   # free the cached grids of this MOF
    if failed:                                  # no cost rows, no clean-up: leave the run folders for inspection
        with _FAIL_LOCK:
            fp = os.path.join(cfg["out"], "adaptive_failures.csv"); new = not os.path.exists(fp)
            with open(fp, "a") as fh:
                if new: fh.write("timestamp,framework,reason,exit_codes,wall_s\n")
                fh.write(f"{datetime.datetime.now().isoformat(timespec='seconds')},{name},\"{failed}\","
                         f"{'/'.join(str(p.poll()) for p in procs.values())},{wall:.1f}\n")
        return dict(mof=name, converged=False, empty=False, tanimoto=None, conv_cycles=0, snapshots=None,
                    loading=None, gpu_h_field=round(2 * wall / 3600.0, 4), wall=round(wall, 1), failed=failed)
    if not empty:                               # provenance of the pair kept: which checkpoints, which rule
        with _FAIL_LOCK:
            fp = os.path.join(cfg["out"], "adaptive_certified.csv"); new = not os.path.exists(fp)
            with open(fp, "a") as fh:
                if new: fh.write("timestamp,framework,status,snapshots_a,snapshots_b,tanimoto,passes_required,rule\n")
                fh.write(f"{datetime.datetime.now().isoformat(timespec='seconds')},{name},{'conv' if converged else 'cap'},"
                         f"{kept[sa]},{kept[sb]},{final_tan:.6f},{cfg['stable']},"
                         f"{'every_poll' if cfg.get('count_repeat_polls') else 'new_checkpoint_on_both'}\n")
    for seed in (sa, sb):                       # disk hygiene at 0.5-A grids (cubes are ~25x bigger)
        # KEEP Movies/ (final configuration frames) and Restart/ (equilibrated state):
        # they allow re-binning / cheap re-generation of the density grid at a DIFFERENT
        # resolution (e.g. 40x40x40) later without re-equilibrating from scratch.
        for junk in ("Lambda", "TMMC", "FirstBead", "AllData"):
            shutil.rmtree(os.path.join(dirs[seed], junk), ignore_errors=True)
        for f in ("DensityGrid/System_0",):
            fdir = os.path.join(dirs[seed], f)
            if os.path.isdir(fdir):
                for fn in os.listdir(fdir):
                    if fn.endswith(".vtk"):
                        try: os.remove(os.path.join(fdir, fn))
                        except OSError: pass
    # Cost/loading: we killed the runs, so gRASPA never printed "Work took"/loading.
    # Record measured wall-time and read loading straight off the converged grid.
    cyc = (conv_snap or 0) * cfg["sample"]
    inp = field_cost.parse_input(os.path.join(dirs[sa], "simulation.input"))
    ts = datetime.datetime.now().isoformat(timespec="seconds")
    loading = None
    for gpu, seed in zip(gpus, (sa, sb)):
        load = grid_loading(dirs[seed], cfg["sites"])
        if loading is None: loading = load
        row = {k: "" for k in field_cost.FIELDS}
        row.update(timestamp=ts, run_dir=dirs[seed], framework=name,
                   adsorbate=inp.get("adsorbate"), temperature_K=inp.get("temperature_K"),
                   pressure_Pa=inp.get("pressure_Pa"), replicate=seed, gpu_id=gpu, gpus=1,
                   init_cycles=cfg["init"], prod_cycles=cyc, snapshots=conv_snap,
                   work_seconds=round(wall, 1), gpu_hours=round(wall / 3600.0, 6),
                   loading_molecules=(round(load, 4) if load is not None else ""),
                   notes=f"adaptive {name} s{seed} {'conv' if converged else ('empty' if empty else 'cap')}")
        field_cost.append_csv(row, cfg["cost_csv"])
    return dict(mof=name, converged=converged, empty=empty, tanimoto=final_tan,
                conv_cycles=cyc, snapshots=conv_snap, loading=loading,
                gpu_h_field=round(2 * wall / 3600.0, 4), wall=round(wall, 1))


def main(argv=None):
    ap = argparse.ArgumentParser(description="Adaptive-cycle gRASPA density-field runner.")
    ap.add_argument("--mof"); ap.add_argument("--uc", help='unit cells "nx ny nz"')
    ap.add_argument("--mof-list", help="file: 'name nx ny nz' per line (# comments ok)")
    ap.add_argument("--seeds", default="1 999")
    ap.add_argument("--init", type=int, default=50000)
    ap.add_argument("--sample", type=int, default=10, help="DensityGridSampleEvery")
    ap.add_argument("--spacing", type=float, default=None,
                    help="if set, override DensityGridPoints per MOF: RASPA2-style N=int(L/spacing) bumped odd, per supercell axis")
    ap.add_argument("--checkpoint", type=int, default=200000, help="DensityGridWriteEvery (convergence-check granularity)")
    ap.add_argument("--max-cycles", type=int, default=8000000, help="production-cycle cap")
    ap.add_argument("--threshold", type=float, default=0.75)
    ap.add_argument("--sites", type=int, default=1, help="adsorbate pseudo-atoms/molecule (Xe=1, CO2=3)")
    ap.add_argument("--stable", type=int, default=2, help="consecutive passing checks required (each on a new checkpoint of both replicas)")
    ap.add_argument("--count-repeat-polls", action="store_true",
                    help="pre-2026-11-29 behaviour: every passing poll counts, even a re-read of the same checkpoint pair")
    ap.add_argument("--min-snap", type=int, default=200, help="min snapshots before declaring EMPTY")
    ap.add_argument("--poll", type=int, default=20, help="seconds between convergence checks")
    ap.add_argument("--gpus", default="0 1")
    ap.add_argument("--input-dir", default="/home/nvidia/Smoke_Test/INPUT")
    ap.add_argument("--cif-dir", default="/home/nvidia/Smoke_Test/target")
    ap.add_argument("--out", default="/data/pilot/xe_adaptive")
    ap.add_argument("--cost-csv", default="/data/pilot/pilot_costs.csv")
    ap.add_argument("--tools", default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--bin", default="/home/nvidia/gRASPA/src_clean/nvc_main.x")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args(argv)

    mofs = []
    if a.mof_list:
        for ln in open(a.mof_list):
            ln = ln.split("#")[0].split()
            if len(ln) >= 4: mofs.append((ln[0], f"{ln[1]} {ln[2]} {ln[3]}"))
    elif a.mof and a.uc:
        mofs.append((a.mof, a.uc))
    else:
        ap.error("give --mof + --uc, or --mof-list")
    seeds = a.seeds.split(); gpus = a.gpus.split()
    cfg = dict(seeds=seeds, init=a.init, sample=a.sample, checkpoint=a.checkpoint, spacing=a.spacing,
               max_cycles=a.max_cycles, threshold=a.threshold, sites=a.sites, stable=a.stable,
               min_snap=a.min_snap, poll=a.poll, input_dir=a.input_dir, cif_dir=a.cif_dir,
               count_repeat_polls=a.count_repeat_polls,
               out=a.out, cost_csv=a.cost_csv, tools=a.tools, bin=a.bin)
    print(f"adaptive: {len(mofs)} MOFs, seeds {seeds}, checkpoint {a.checkpoint:,}, "
          f"cap {a.max_cycles:,}, threshold {a.threshold}, {len(gpus)} GPUs ({len(gpus)//2} MOFs concurrent)")
    if a.dry_run:
        for n, uc in mofs: print(f"  {n}  uc={uc}")
        return 0
    os.makedirs(a.out, exist_ok=True)

    # GPU pool: 2 GPUs per MOF, up to len(gpus)//2 concurrent
    free = list(gpus); lock = threading.Lock(); results = []; rlock = threading.Lock()
    plog = lambda m: print(m, flush=True)
    def worker(name, uc):
        while True:
            with lock:
                if len(free) >= 2: pair = [free.pop(0), free.pop(0)]; break
            time.sleep(2)
        try:
            r = run_field(name, uc, pair, cfg, plog)
        except Exception as e:                  # a worker error must reach the exit code, not die with its thread
            plog(f"[{name}] FAILED: driver exception {e!r}")
            r = dict(mof=name, converged=False, empty=False, tanimoto=None, conv_cycles=0, snapshots=None,
                     loading=None, gpu_h_field=0, wall=0, failed=f"driver exception {e!r}")
        finally:
            with lock: free.extend(pair)
        with rlock: results.append(r)
    threads = [threading.Thread(target=worker, args=(n, uc)) for n, uc in mofs]
    for t in threads: t.start()
    for t in threads: t.join()

    print("\n=== ADAPTIVE RESULTS ===")
    conv_csv = os.path.join(a.out, "adaptive_convergence.csv")
    tot_gpuh = 0.0
    with open(conv_csv, "w") as fh:
        fh.write("framework,status,tanimoto,loading,conv_cycles,gpu_h_field\n")
        for r in sorted(results, key=lambda r: r["mof"]):
            tan = f"{r['tanimoto']:.3f}" if r["tanimoto"] is not None else "na"
            load = f"{r['loading']:.1f}" if r.get("loading") is not None else "na"
            status = "FAILED" if r.get("failed") else "EMPTY" if r["empty"] else ("CONVERGED" if r["converged"] else "CAP-REACHED")
            tot_gpuh += r.get("gpu_h_field", 0) or 0
            print(f"  {r['mof']:14s} {status:11s} T={tan:>6s} load={load:>6s} "
                  f"@ {r['conv_cycles']:>9,} cyc  {r.get('gpu_h_field',0):.4f} GPU-h")
            fh.write(f"{r['mof']},{status},{tan},{load},{r['conv_cycles']},{r.get('gpu_h_field',0)}\n")
    print(f"total: {tot_gpuh:.3f} GPU-h for {len(results)} fields  ->  {conv_csv} ; costs -> {a.cost_csv}")
    nfail = sum(1 for r in results if r.get("failed")) + (len(mofs) - len(results))
    if nfail:
        print(f"FAILED: {nfail} of {len(mofs)} MOFs (see {os.path.join(a.out, 'adaptive_failures.csv')}); exit code 1")
    return 1 if nfail else 0


if __name__ == "__main__":
    raise SystemExit(main())
