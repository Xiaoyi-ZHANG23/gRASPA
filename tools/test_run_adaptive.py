#!/usr/bin/env python3
"""test_run_adaptive.py — CPU self-test of run_adaptive.py's stopping and failure rules, with a FAKE simulator.

No GPU and no gRASPA binary are used. The fake simulator (this same file, called with --fake-sim) writes Gaussian
.cube density grids with a "<n> snapshots" header into DensityGrid/System_0/, the way gRASPA flushes checkpoints.
Its behaviour is set by the environment variable FAKE_SIM_MODE:
  converge   new checkpoint every FAKE_SIM_DT s; the two seeds' grids approach each other (Tanimoto rises past 0.75)
  stuck      ONE checkpoint, identical for both seeds (Tanimoto 1.0), never advanced; exits 0 after FAILED_LIFE s
  cap        new checkpoints with independent noise (Tanimoto stays low) until the cycle cap, then exits 0
  fail       exits with code 3 at once, no grid
Cases checked:
  1 converge            -> CONVERGED; two DIFFERENT checkpoint pairs counted; the pair on disk is the certified pair
  2 stuck               -> never certified on a re-read checkpoint; early exit below the cap -> FAILED, exit code 1, no cost rows
  3 stuck + --count-repeat-polls -> CONVERGED (reproduces the old counting)
  4 cap                 -> CAP-REACHED with positive production cycles in the cost rows
  5 fail                -> FAILED, exit code 1, no cost rows, a line in adaptive_failures.csv
Inputs: a real simulation.input + .def template and CIF (--template: a run folder that holds them). Outputs: a temporary folder,
removed unless --keep. Exit code 0 only if every case passes.

Example:
  python3 tools/test_run_adaptive.py --template <run folder with simulation.input, the .def files and the CIF>
"""
import argparse, csv, glob, os, re, shutil, subprocess, sys, tempfile, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DIMS = (12, 10, 8); SAMPLE = 10; CAP = 600            # cap = 60 snapshots


def write_cube(path, dens, snaps):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        fh.write("fake density grid\n")
        fh.write(f"Component 1 (Xe); scalar = number density [molecules/Angstrom^3]; {snaps} snapshots\n")
        fh.write("    1    0.000000    0.000000    0.000000\n")
        for n, v in zip(dens.shape, np.eye(3)): fh.write(f"{n} {v[0]:.6e} {v[1]:.6e} {v[2]:.6e}\n")
        fh.write("    1    1.000000    0.000000    0.000000    0.000000\n")
        flat = dens.ravel()
        for i in range(0, flat.size, 6): fh.write(" ".join(f"{x:.6e}" for x in flat[i:i + 6]) + "\n")
    os.replace(tmp, path)


def fake_sim():
    txt = open("simulation.input").read()
    seed = int(re.search(r"^RandomSeed\s+(\d+)", txt, re.M).group(1))
    cap = int(re.search(r"^NumberOfProductionCycles\s+(\d+)", txt, re.M).group(1))
    mode = os.environ["FAKE_SIM_MODE"]; dt = float(os.environ.get("FAKE_SIM_DT", "1.5")); life = float(os.environ.get("FAKE_SIM_LIFE", "8"))
    if mode == "fail": sys.exit(3)
    os.makedirs("DensityGrid/System_0", exist_ok=True); g = "DensityGrid/System_0/DensityGrid_1_Xe.cube"
    base = np.random.default_rng(12345).random(DIMS) + 0.5; rng = np.random.default_rng(seed)
    if mode == "stuck":
        write_cube(g, base, 11); time.sleep(life); sys.exit(0)
    k = 0
    while True:
        k += 1; snaps = 10 * k + 1
        noise = rng.standard_normal(DIMS) * (1.2 / k if mode == "converge" else 3.0)
        write_cube(g, np.abs(base + noise), snaps)
        if snaps * SAMPLE >= cap: sys.exit(0)
        time.sleep(dt)


def run_case(tag, mode, extra, tmp, keep_env):
    out = f"{tmp}/{tag}"; cost = f"{tmp}/{tag}_costs.csv"
    env = dict(os.environ, FAKE_SIM_MODE=mode, **keep_env)
    cmd = [sys.executable, f"{HERE}/run_adaptive.py", "--mof", MOF, "--uc", "1 1 1", "--gpus", "0 0", "--poll", "1", "--init", "0",
           "--sample", str(SAMPLE), "--max-cycles", str(CAP), "--min-snap", "5", "--input-dir", f"{tmp}/INPUT", "--cif-dir", f"{tmp}/INPUT",
           "--out", out, "--cost-csv", cost, "--bin", f"{tmp}/fake_sim.sh"] + extra
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=300)
    status = next(csv.DictReader(open(f"{out}/adaptive_convergence.csv")))["status"]
    rows = list(csv.DictReader(open(cost))) if os.path.exists(cost) else []
    return p.returncode, status, rows, p.stdout + p.stderr, out


def tani(a, b):
    a = a.ravel(); b = b.ravel(); ab = float(a @ b); return ab / float(a @ a + b @ b - ab)


if __name__ == "__main__":
    if "--fake-sim" in sys.argv: fake_sim()
    ap = argparse.ArgumentParser(); ap.add_argument("--keep", action="store_true"); ap.add_argument("--template", required=True, help="run folder with simulation.input, the .def files and the CIF")
    a = ap.parse_args()
    sys.path.insert(0, HERE); from gridio import load_grid
    tmp = tempfile.mkdtemp(prefix="test_run_adaptive_"); os.makedirs(f"{tmp}/INPUT")
    for f in os.listdir(a.template):
        if f.endswith((".def", ".cif")) or f == "simulation.input": shutil.copy(f"{a.template}/{f}", f"{tmp}/INPUT")
    MOF = glob.glob(f"{tmp}/INPUT/*.cif")[0].split("/")[-1][:-4]
    s = open(f"{tmp}/INPUT/simulation.input").read()
    open(f"{tmp}/INPUT/simulation.input", "w").write(re.sub(r"^DensityGridPoints .*", "DensityGridPoints        %d %d %d" % DIMS, s, flags=re.M))
    open(f"{tmp}/fake_sim.sh", "w").write(f"#!/bin/bash\nexec {sys.executable} {os.path.abspath(__file__)} --fake-sim\n"); os.chmod(f"{tmp}/fake_sim.sh", 0o755)
    fails = []
    def check(name, cond, detail=""):
        print(f"  {'ok  ' if cond else 'FAIL'} {name} {detail}"); (None if cond else fails.append(name))

    print("case 1: converge")
    rc, st, rows, log, out = run_case("converge", "converge", [], tmp, dict(FAKE_SIM_DT="0.7"))
    cert = list(csv.DictReader(open(f"{out}/adaptive_certified.csv")))[0]
    counted = [tuple(m) for m in re.findall(r"snaps (\d+)/(\d+)  Tanimoto=[\d.]+  stable=[12]/2\n", log)]
    ga = load_grid(f"{out}/{MOF}/s1/DensityGrid/System_0/DensityGrid_1_Xe.cube")[0]; gb = load_grid(f"{out}/{MOF}/s999/DensityGrid/System_0/DensityGrid_1_Xe.cube")[0]
    hdr = [int(re.search(r"(\d+) snapshots", open(f"{out}/{MOF}/s{x}/DensityGrid/System_0/DensityGrid_1_Xe.cube").read(300)).group(1)) for x in (1, 999)]
    check("status CONVERGED, exit 0", rc == 0 and st == "CONVERGED", f"(rc {rc}, {st})")
    check("the two counted passes are different checkpoints on both replicas", len(counted) >= 2 and int(counted[-1][0]) > int(counted[-2][0]) and int(counted[-1][1]) > int(counted[-2][1]), str(counted[-2:]))
    check("pair on disk = certified pair (snapshot counts)", hdr == [int(cert["snapshots_a"]), int(cert["snapshots_b"])], f"{hdr} vs {cert['snapshots_a']}/{cert['snapshots_b']}")
    check("Tanimoto of the pair on disk = certified Tanimoto and >= 0.75", abs(tani(ga, gb) - float(cert["tanimoto"])) < 1e-5 and tani(ga, gb) >= 0.75, f"({tani(ga, gb):.6f} vs {cert['tanimoto']})")
    check("two cost rows with positive production cycles", len(rows) == 2 and all(float(r["prod_cycles"]) > 0 for r in rows))

    print("case 2: stuck (one checkpoint, never advanced)")
    rc, st, rows, log, out = run_case("stuck", "stuck", [], tmp, dict(FAKE_SIM_LIFE="6"))
    check("never certified on a re-read checkpoint", "stable=2/2" not in log and "no new checkpoint on both replicas" in log)
    check("early exit below the cap -> FAILED, exit 1, no cost rows", rc == 1 and st == "FAILED" and not rows, f"(rc {rc}, {st}, {len(rows)} rows)")

    print("case 3: stuck with --count-repeat-polls (behaviour before 2026-11-29)")
    rc, st, rows, log, out = run_case("stuck_legacy", "stuck", ["--count-repeat-polls"], tmp, dict(FAKE_SIM_LIFE="30"))
    check("old rule certifies the re-read checkpoint", rc == 0 and st == "CONVERGED" and "stable=2/2" in log, f"(rc {rc}, {st})")

    print("case 4: cap")
    rc, st, rows, log, out = run_case("cap", "cap", [], tmp, dict(FAKE_SIM_DT="0.2"))
    check("CAP-REACHED, exit 0, positive cycles at the cap", rc == 0 and st == "CAP-REACHED" and len(rows) == 2 and all(float(r["prod_cycles"]) >= CAP for r in rows),
          f"(rc {rc}, {st}, cycles {[r['prod_cycles'] for r in rows]})")

    print("case 5: simulator fails at once")
    rc, st, rows, log, out = run_case("fail", "fail", [], tmp, {})
    check("FAILED, exit 1, no cost rows, failure recorded", rc == 1 and st == "FAILED" and not rows and os.path.exists(f"{out}/adaptive_failures.csv"), f"(rc {rc}, {st}, {len(rows)} rows)")

    print(f"{'ALL PASSED' if not fails else 'FAILED: ' + ', '.join(fails)}  ({tmp}{' kept' if a.keep or fails else ' removed'})")
    if not (a.keep or fails): shutil.rmtree(tmp)
    sys.exit(1 if fails else 0)
