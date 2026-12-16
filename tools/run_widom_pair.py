#!/usr/bin/env python3
"""run_widom_pair.py — replicate-pair Widom insertion grids with a Tanimoto quality gate.

Per MOF: two pure-Widom gRASPA runs (ghost insertions only; distinct nonzero seeds) on
2 GPUs, N samples each (cap semantics: fixed length — the Widom grid is written once at
end of production, so there is no live checkpoint to adapt on). Afterwards the per-voxel
mean Rosenbluth weight fields (meanW column of WidomEnergyGrid_*.grid) of the two
replicates are compared with the continuous Tanimoto; T >= --threshold is the PASS gate
(recorded, like the ads cap: a fail is kept and flagged, not discarded).

Gate (--gate): "meanw" (legacy) = continuous Tanimoto on the per-voxel mean Rosenbluth
weight — fine for apolar sphericals (Xe), but diverges for polar/multisite guests (CO2:
orientation-dependent e^-bE is heavy-tailed).
"ew" = agreement of the Boltzmann-weighted insertion energy E_W = sum(E*W)/sum(W) over
voxels sampled in both replicates: Spearman >= --threshold (use ~0.95) AND Pearson on
--ew-clip pctile-clipped values >= --ew-pearson (default 0.90; clip default 2-98,
excluding the repulsive-core tail — see ew_gate_scores).

Grid dimensioning is RASPA2-style from --spacing (N = int(L/spacing) bumped odd per
supercell axis). Disk hygiene: junk dirs removed; .grid and .cube outputs gzipped after
the check. Resumable via DONE markers. MOF list lines: "name nx ny nz".

One-shot generators (--method scan|stratified):
the same pair machinery stages WidomEnergyGridMethod/Trials/Seed (+ optional Threshold in
KELVIN, OrientationScheme) instead of MC cycles (all cycle counts forced to 0); the two seeds
become the two WidomEnergyGridSeed values; escalation on a failed gate = full rerun at 2X
(--escalate-x times). The ScanInfo_*.txt sidecar of each member is collected into widom.json.
Certificate PRECONDITIONS are enforced from the .grid '#' headers before any gate is scored:
both members must share generator/method, X, threshold and label and use different seeds —
mc, scan and stratified grids are three observable classes that are never certified or
trained together. PREFLIGHT (all methods): every multi-site .def staged from --input-dir must
have the binning/scan anchor as atom 0 (CO2.def must be C-first; --anchor-atom for others).
TEMPERATURE: the certificate (dF_K in Kelvin, Boltzmann weights) runs at the staged run's
`Temperature` (read from --input-dir/simulation.input, or --temperature), recorded as
temperature_K in widom.json and cross-checked against the sidecar's `temperature =` line —
never at widom_certificate.py's 298 K default silently.
CERTIFICATE SUPPORT (--cert-support, passed through to widom_certificate.certify): `eads:K` = the ENERGY-DEFINED "adsorption-possible" support —
every voxel with count > 0, meanW > 0 and E_W <= K Kelvin in BOTH members (default K = 0: the
attractive region). This is the rule for the one-shot generators: walls are removed by
construction (count = 0), θ censors the repulsive shell, and the E_ads cut drops the surviving
attractive/repulsive boundary voxels, which carry no Boltzmann weight (dF_K unchanged) but a large
relative replicate noise in the UNWEIGHTED T_wd (see widom_certificate.py). E_ads is a CERTIFICATION parameter, not a
generation one (θ = 5000 K still governs generation). `all` = every voxel with count > 0 and
meanW > 0 in both members (selectable); `deepestQ` (e.g. deepest20) = the legacy quantile rule the
MC production waves were certified with, THE rule for mc grids (they cannot remove walls). Default
`auto` = eads:0 for scan|stratified, deepest20 for mc. The rule is recorded in widom.json
(`cert_support`, `cert_support_eads`, `cert_quantile`, `cert_support_voxels`, `cert_n_eff`,
`cert_support_jaccard` = Jaccard overlap of the two members' individual adsorption masks under the
rule, reported not gated); never compare numbers across rules.

Example (CO2 production):
  python3 run_widom_pair.py --mof-list wave_valtest_co2.txt --input-dir INPUT_co2_widom \
    --cif-dir graspa_cifs --out coarse05/widom/co2 --samples 1000000 --spacing 1.0 \
    --gate ew --threshold 0.95 --ew-pearson 0.90 --timeout 14400 --gpus "0 1 2 3 4 5 6 7"
Example (scan pilot, theta off, X = 32, certificate gate):
  python3 run_widom_pair.py --mof-list pilot.txt --input-dir INPUT_co2_widom --cif-dir graspa_cifs \
    --out pilot/scan_x32 --method scan --trials 32 --spacing 1.0 --gate cert --gpus "0 1" \
    --bin /path/to/gridgen/nvc_main.x
"""
from __future__ import annotations
import argparse, gzip, json, os, queue, re, shutil, subprocess, sys, threading, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import prescreen
from run_adaptive import sh_env
from field_convergence import tanimoto
from widom_certificate import certify, parse_support, support_eads

def grid_dims(cif, uc, spacing):
    cell = prescreen.read_cif_cell(cif)
    dims = []
    for L, r in zip(cell[:3], uc):
        n = int((L * r) / spacing); n += (n % 2 == 0); dims.append(max(n, 5))
    return dims

def read_widom_cols(griddir):
    """(count, meanW, E_W) columns from the (possibly gzipped) Widom .grid;
    '?'/empty voxels -> 0 for meanW, nan for E_W (masked out via count)."""
    fs = [f for f in os.listdir(griddir) if f.endswith(".grid") or f.endswith(".grid.gz")]
    if not fs: return None
    p = os.path.join(griddir, sorted(fs)[0])
    op = gzip.open if p.endswith(".gz") else open
    cnt, mw, ew = [], [], []
    with op(p, "rt", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip(): continue
            c = ln.split()
            if len(c) < 9: continue
            cnt.append(0.0 if c[3] == "?" else float(c[3]))
            mw.append(0.0 if c[4] == "?" else float(c[4]))
            ew.append(np.nan if c[6] == "?" else float(c[6]))
    if not mw: return None
    return np.array(cnt), np.array(mw), np.array(ew)

def set_kw(txt, key, value):
    """Set 'key value' in simulation.input text: replace the existing line (exact first token)
    or append one. gRASPA matches keywords by substring + exact-token guard, so a stale line
    left behind would be parsed too — hence replace, never duplicate."""
    pat = re.compile(rf"^{re.escape(key)}[ \t].*$", re.MULTILINE)
    line = f"{key}  {value}"
    if pat.search(txt): return pat.sub(line, txt, count=1)
    return txt.rstrip("\n") + "\n" + line + "\n"

def grid_files(griddir):
    """Files in WidomEnergyGrid/System_0 whose name contains '.grid'. widom_certificate.py takes
    the FIRST such file (unsorted listdir), so there must be exactly one (hard rule: no new
    output file may carry '.grid' in its name — sidecars are ScanInfo_*.txt / *_WallFraction.cube)."""
    return [f for f in os.listdir(griddir) if ".grid" in f] if os.path.isdir(griddir) else []

def grid_header_meta(griddir):
    """Parse the one-shot generator's header line
    '# generator=.. method=.. X=.. scheme=.. seed=.. thresholdK=.. label=..' of the (possibly
    gzipped) Widom .grid into a dict; None for an mc-generated grid (no such line)."""
    fs = [f for f in os.listdir(griddir) if f.endswith(".grid") or f.endswith(".grid.gz")]
    if not fs: return None
    p = os.path.join(griddir, sorted(fs)[0])
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt", errors="replace") as fh:
        for ln in fh:
            if not ln.startswith("#"): break
            if ln.startswith("# generator="):
                return dict(re.findall(r"(\w+)=(\S+)", ln.split("(")[0]))
    return None

def pair_preconditions(ha, hb, nfa=1, nfb=1):
    """Certificate preconditions: one '.grid' file per member; both members
    from the SAME observable class (generator/method, X, scheme, threshold, label) and from
    DIFFERENT seeds. mc grids carry no header -> (None, None) is a valid mc/mc pair. Returns
    (ok, description)."""
    if nfa != 1 or nfb != 1:
        return False, f"expected exactly one '.grid' file per System_0, found {nfa} and {nfb}"
    if ha is None and hb is None: return True, "mc/mc"
    if (ha is None) != (hb is None):
        return False, "generator mismatch (mc vs one-shot): never mix observable classes"
    for k in ("generator", "method", "X", "scheme", "thresholdK", "label"):
        if ha.get(k) != hb.get(k): return False, f"{k} mismatch: {ha.get(k)} vs {hb.get(k)}"
    if ha.get("seed") == hb.get("seed"):
        return False, f"identical seed {ha.get('seed')}: not a replicate pair"
    return True, f"{ha.get('method')}/X={ha.get('X')}/theta={ha.get('thresholdK')}/{ha.get('label')}"

def read_scaninfo(griddir):
    """Collect the one-shot generator's ScanInfo_*.txt sidecar (its reproducibility record):
    the raw lines plus the numbers the pilot tabulates. None when absent (mc runs)."""
    fs = sorted(f for f in os.listdir(griddir) if f.startswith("ScanInfo_") and f.endswith(".txt")) if os.path.isdir(griddir) else []
    if not fs: return None
    lines = open(os.path.join(griddir, fs[0]), errors="replace").read().splitlines()
    def grab(pat, cast=float):
        for ln in lines:
            m = re.search(pat, ln)
            if m: return cast(m.group(1))
        return None
    return dict(file=fs[0], lines=lines,
                residual_K=grab(r"residual \(kernel - MC path\) = ([-+0-9.eE]+) K"),
                temperature_K=grab(r"temperature = ([-+0-9.eE]+) K"),          # the generator's own T (SystemComponents.Temperature)
                wall_trials=grab(r"trials: total \d+, evaluated \d+, wall (\d+)", int),
                above_threshold_trials=grab(r"above-threshold (\d+)", int),
                prefilter_margin_K=grab(r"margin = ([-+0-9.eE]+) K"),
                fourier_minE_pass=grab(r"minE pass (\d+)", int),
                se_rms_support_K=grab(r"se_rms_support_K = ([-+0-9.eE]+)"),   # per-voxel error map summary over ALL non-wall voxels (rule all; None when nan/absent)
                se_rms_deepest20_K=grab(r"se_rms_deepest20_K = ([-+0-9.eE]+)"),   # same over the legacy deepest-20 % support (continuity with earlier sidecars)
                se_rms_eads0_K=grab(r"se_rms_eads0_K = ([-+0-9.eE]+)"),   # same over the adsorption-possible voxels E_W <= 0 K (rule eads:0 = the certificate default)
                se_rms_support_rule=grab(r"se_rms_support_K = [-+0-9.eE]+ \(rule: (\w+)", str),
                adsorption_possible_voxels=grab(r"adsorption-possible \(E_W<=0 K[^)]*\) (\d+)", int),   # census of the eads:0 support (single member)
                wall_time_s=grab(r"wall time = ([-+0-9.eE]+) s"),
                stage_a_s=grab(r"\(Stage A ([-+0-9.eE]+) s"),
                stage_b_s=grab(r"Stage B ([-+0-9.eE]+) s\)"))

def input_temperature(txt, default=298.0):
    """The run's `Temperature` (Kelvin) from simulation.input text — the T the certificate's dF_K
    and Boltzmann weights must use (gRASPA reads the first token-exact `Temperature` line).
    Falls back to `default` (with the caller warning) when the keyword is absent."""
    m = re.search(r"^[ \t]*Temperature[ \t]+([-+0-9.eE]+)", txt, re.MULTILINE)
    return float(m.group(1)) if m else None

def def_first_atom(path):
    """(number of atoms, pseudo-atom name of atom 0) from a molecule .def ('# atomic positions')."""
    lines = open(path, errors="replace").read().splitlines()
    n = None; first = None
    for i, ln in enumerate(lines):
        s = ln.strip().lower()
        if s.startswith("#") and "number of atoms" in s and n is None:
            for nx in lines[i + 1:]:
                if nx.strip(): n = int(nx.split()[0]); break
        if s.startswith("#") and "atomic positions" in s:
            for nx in lines[i + 1:]:
                if nx.strip() and not nx.strip().startswith("#"): first = nx.split()[1]; break
            break
    return n, first

def preflight_defs(input_dir, anchor_atom, log):
    """PREFLIGHT: atom 0 of the staged molecule .def is the
    observable's anchor — the MC first bead that bins a sample, and the scan generator's fixed
    anchor site — so an O-first CO2.def would silently produce a different, non-comparable
    grid. CO2.def must be C-first (hard stop); other multi-site defs must match --anchor-atom
    when given and only warn otherwise; monatomic defs are exempt."""
    problems = []
    skip = {"pseudo_atoms.def", "force_field.def", "force_field_mixing_rules.def"}
    for f in sorted(os.listdir(input_dir)):
        if not f.endswith(".def") or f in skip: continue
        n, first = def_first_atom(os.path.join(input_dir, f))
        if first is None:
            log(f"preflight: {f}: no '# atomic positions' block found, not checked"); continue
        if n is not None and n <= 1: continue      # monatomic: the only atom is the anchor
        want = anchor_atom
        if want is None and f[:-4].upper() == "CO2": want = "C"
        if want is None:
            log(f"preflight WARNING: {f} is multi-site and --anchor-atom not given; atom 0 = {first} is the anchor"); continue
        if re.match(rf"^{re.escape(want)}(?:[_\d]|$)", first):
            log(f"preflight: {f}: atom 0 = {first} ({n} sites) — anchor OK")
        else:
            problems.append(f"{f}: atom 0 is '{first}', expected anchor '{want}' first (C-first CO2.def rule)")
    for p in problems: print("PREFLIGHT FAILED: " + p, file=sys.stderr)
    if problems: sys.exit(2)

def _pearson(a, b):
    if a.size < 2 or np.std(a) == 0 or np.std(b) == 0: return float("nan")
    return float(np.corrcoef(a, b)[0, 1])

def ew_gate_scores(ga, gb, clip=(2.0, 98.0)):
    """Replicate agreement of the Boltzmann-weighted energy field E_W over voxels
    sampled in BOTH runs: (spearman, pearson on pctile-clipped values). Default clip
    2-98: the excluded tail is dominated by repulsive-core voxels (W~0, huge +E),
    physically irrelevant to adsorption and pure noise in E_W."""
    (ca, _, ea), (cb, _, eb) = ga, gb
    j = (ca > 0) & (cb > 0) & np.isfinite(ea) & np.isfinite(eb)
    if j.sum() < 100: return float("nan"), float("nan")
    a, b = ea[j], eb[j]
    S = _pearson(np.argsort(np.argsort(a)).astype(float),
                 np.argsort(np.argsort(b)).astype(float))
    lo, hi = np.percentile(np.concatenate([a, b]), list(clip))
    P = _pearson(np.clip(a, lo, hi), np.clip(b, lo, hi))
    return S, P

def gzip_outputs(d):
    gdir = os.path.join(d, "WidomEnergyGrid", "System_0")
    if not os.path.isdir(gdir): return
    for fn in os.listdir(gdir):
        if fn.endswith(".grid") or fn.endswith(".cube"):
            p = os.path.join(gdir, fn)
            with open(p, "rb") as fi, gzip.open(p + ".gz", "wb", compresslevel=6) as fo:
                shutil.copyfileobj(fi, fo)
            os.remove(p)

def run_one(cfg, name, uc, log):
    base = os.path.join(cfg["out"], name)
    if os.path.exists(os.path.join(base, "DONE")):
        return None
    dims = grid_dims(os.path.join(cfg["cif_dir"], name + ".cif"), uc, cfg["spacing"])
    seeds = cfg["seeds"]; dirs = {}
    # acquire 2 GPUs
    while True:
        with cfg["lock"]:
            if len(cfg["free"]) >= 2:
                pair = [cfg["free"].pop(0), cfg["free"].pop(0)]; break
        time.sleep(3)
    t0 = time.time()
    scan = cfg["method"] != "mc"    # one-shot scan|stratified generator (no MC cycles; X trials per voxel)
    if scan:
        # ladder over X: X, 2X, ... — the plan's "escalation = full rerun at 2X (non-nested)"
        stages = [cfg["trials"] * (2 ** i) for i in range(cfg["escalate_x"] + 1)]
    else:
        # STAGED ESCALATION: cap/16 -> cap/4 -> cap; escalate only if the replicate gate fails.
        # (The Widom grid is written once at end of run, so adaptivity = rerun longer on failure.)
        stages = sorted({max(50000, cfg["samples"] // 16), max(50000, cfg["samples"] // 4), cfg["samples"]})
    T = None; ok = False; rcs = {}; used = stages[0]; nesc = 0; pre = None
    # the certificate's temperature = the staged run's `Temperature` (dF_K is in Kelvin and the
    # support weights are exp(-E_W/T)); never the certificate's 298 K default silently
    tempK = cfg.get("temperature_k")
    if tempK is None:
        tempK = input_temperature(open(os.path.join(cfg["input_dir"], "simulation.input")).read())
        if tempK is None:
            tempK = 298.0; log(f"[{name}] WARNING: no `Temperature` line in the template; certificate at 298 K")
    try:
        for si, nsamp in enumerate(stages):
            used = nsamp; procs = {}
            for seed, gpu in zip(seeds, pair):
                d = os.path.join(base, f"s{seed}"); dirs[seed] = d
                shutil.rmtree(d, ignore_errors=True); os.makedirs(d, exist_ok=True)
                for f in os.listdir(cfg["input_dir"]):
                    if f.endswith(".def"): shutil.copy(os.path.join(cfg["input_dir"], f), d)
                shutil.copy(os.path.join(cfg["cif_dir"], name + ".cif"), d)
                txt = open(os.path.join(cfg["input_dir"], "simulation.input")).read()
                for pat, rep in {
                    r"FrameworkName PLACEHOLDER": f"FrameworkName {name}",
                    r"UnitCells 0 PLACEHOLDER": f"UnitCells 0 {uc[0]} {uc[1]} {uc[2]}",
                    r"^RandomSeed .*": f"RandomSeed  {seed}",
                    r"^NumberOfProductionCycles .*": f"NumberOfProductionCycles     {0 if scan else nsamp}",
                    r"^WidomEnergyGridPoints .*": f"WidomEnergyGridPoints   {dims[0]} {dims[1]} {dims[2]}",
                }.items():
                    txt = re.sub(pat, rep, txt, flags=re.MULTILINE)
                if scan:
                    # one-shot: zero MC cycles; the seed pair keys the generator, X = this ladder step
                    for key in ("NumberOfInitializationCycles", "NumberOfEquilibrationCycles"):
                        txt = set_kw(txt, key, "0")
                    txt = set_kw(txt, "WidomEnergyGridMethod", cfg["method"])
                    txt = set_kw(txt, "WidomEnergyGridTrials", str(nsamp))
                    txt = set_kw(txt, "WidomEnergyGridSeed", str(seed))
                    if cfg["threshold_k"] is not None:
                        txt = set_kw(txt, "WidomEnergyGridThreshold", f"{cfg['threshold_k']:g}")
                    if cfg["scheme"]:
                        txt = set_kw(txt, "WidomEnergyGridOrientationScheme", cfg["scheme"])
                open(os.path.join(d, "simulation.input"), "w").write(txt)
                procs[seed] = subprocess.Popen([cfg["bin"]], cwd=d, env=sh_env(gpu),
                    stdout=open(f"{d}/stdout.log", "w"), stderr=open(f"{d}/run.log", "w"))
            try:
                rcs = {s: p.wait(timeout=cfg["timeout"]) for s, p in procs.items()}
            except subprocess.TimeoutExpired:
                for p in procs.values():
                    if p.poll() is None: p.kill()
                rcs = {s: -9 for s in seeds}
                break
            T = None; S = None; P = None; CW = None; CF = None; ok = False; pre = None; CR = None
            try:
                sysA = os.path.join(dirs[seeds[0]], "WidomEnergyGrid", "System_0")
                sysB = os.path.join(dirs[seeds[1]], "WidomEnergyGrid", "System_0")
                ga = read_widom_cols(sysA)
                gb = read_widom_cols(sysB)
                # certificate preconditions from the '#' headers: same observable class, different seeds
                pre_ok, pre = pair_preconditions(grid_header_meta(sysA), grid_header_meta(sysB),
                                                 len(grid_files(sysA)), len(grid_files(sysB)))
                if not pre_ok:
                    log(f"[{name}] certificate PRECONDITION failed ({pre}); pair not scored")
                elif ga is not None and gb is not None and ga[1].size == gb[1].size and ga[1].size > 0:
                    T = float(tanimoto(ga[1], gb[1]))
                    S, P = ew_gate_scores(ga, gb, cfg["ew_clip"])   # recorded diagnostics
                    if cfg["gate"] == "cert":
                        # the shipped widom-only certificate IS the gate
                        r = certify(dirs[seeds[0]], dirs[seeds[1]], cfg["cert_support"],
                                    cfg["threshold"], cfg["df_max"], T=tempK)
                        if r is not None:
                            CW, CF, ok, CR = r["T_wd"], r["dF_K"], r["passed"], r
                    elif cfg["gate"] == "ew":
                        ok = S >= cfg["threshold"] and P >= cfg["ew_pearson"]
                    else:
                        ok = T >= cfg["threshold"]
            except Exception as e:
                log(f"[{name}] grid parse failed: {e}")
            if ok or si == len(stages) - 1:
                break
            nesc += 1
            gv = {"cert": f"T_wd={CW}/dF={CF}K", "ew": f"S={None if S is None else round(S,3)}/P={None if P is None else round(P,3)}"}.get(cfg["gate"], f"T={None if T is None else round(T,3)}")
            log(f"[{name}] {gv} < gate at {nsamp} {'trials/voxel -> escalate x2' if scan else 'samples -> escalate x4'}")
    finally:
        with cfg["lock"]:
            cfg["free"].extend(pair)
    wall = time.time() - t0
    scaninfo = {}
    for seed in seeds:                              # hygiene (+ sidecar collection for the one-shot generators)
        d = dirs[seed]
        if scan:
            scaninfo[f"s{seed}"] = si_ = read_scaninfo(os.path.join(d, "WidomEnergyGrid", "System_0"))
            # the sidecar's se_rms_support_K is at the generator's T; the certificate must be at the same T
            if si_ and si_.get("temperature_K") is not None and abs(si_["temperature_K"] - tempK) > 1e-6:
                log(f"[{name}] WARNING: certificate T {tempK} K != generator T {si_['temperature_K']} K (seed {seed})")
        for junk in ("Movies", "Restart", "Lambda", "TMMC", "FirstBead", "AllData"):
            shutil.rmtree(os.path.join(d, junk), ignore_errors=True)
        gzip_outputs(d)
    rec = dict(mof=name, dims=dims, samples=(0 if scan else used), cap=cfg["samples"], escalations=nesc,
               method=cfg["method"], trials=(used if scan else None), threshold_k=cfg["threshold_k"],
               scheme=cfg["scheme"], precondition=pre, scan=(scaninfo or None), temperature_K=tempK,
               tanimoto=T, gate=cfg["gate"], ew_spearman=S, ew_pearson_clip=P, ew_clip=list(cfg.get("ew_clip",(2.0,98.0))),
               cert_t_wd=CW, cert_df_k=CF,
               # the support rule the certificate ran with (widom_certificate.py): 'eads:K' | 'all' | 'deepestQ';
               # the legacy `cert_quantile` field keeps its old meaning (Q) and is None unless deepestQ;
               # cert_support_eads = the E_ads cutoff [K] under eads:K (None otherwise; a certification
               # parameter, not a generation one); cert_support_jaccard = Jaccard of the members' individual
               # adsorption masks (transparency: reported, not gated)
               cert_support=(CR["support_rule"] if CR else cfg["cert_support"]),
               cert_support_eads=(CR["support_eads"] if CR else support_eads(cfg["cert_support"])),
               cert_quantile=(CR["quantile"] if CR else cfg.get("cert_quantile")),
               cert_support_voxels=(CR["support_voxels"] if CR else None),
               cert_support_jaccard=(CR["support_jaccard"] if CR else None),
               cert_n_eff=(CR["n_eff"] if CR else None),
               passed=bool(ok), rcs=list(rcs.values()), wall_s=round(wall, 1),
               gpu_h=round(2 * wall / 3600, 4))
    json.dump(rec, open(os.path.join(base, "widom.json"), "w"))
    if rcs and all(r == 0 for r in rcs.values()) and T is not None:
        open(os.path.join(base, "DONE"), "w").write("ok\n")
    with cfg["jl"]:
        with open(os.path.join(cfg["out"], "widom_results.jsonl"), "a") as fh:
            fh.write(json.dumps(rec) + "\n")
    gv = {"cert": f"T_wd={CW} dF={CF}K S={S if S is None else round(S,3)}",
          "ew": f"S={S if S is None else round(S,3)} P={P if P is None else round(P,3)} "
                f"T={T if T is None else round(T,3)}"}.get(cfg["gate"], f"T={T if T is None else round(T,3)}")
    log(f"[{name}] dims {dims[0]}x{dims[1]}x{dims[2]}  {gv} "
        f"{'PASS' if ok else 'fail'} @ {used} {'trials/voxel' if scan else 'samples'} ({nesc} escalations, {wall:.0f}s)")
    return rec

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mof-list", required=True, help='lines: "name nx ny nz"')
    ap.add_argument("--input-dir", required=True, help="widom template dir (PLACEHOLDER input + .def)")
    ap.add_argument("--cif-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", type=int, default=4000000)
    ap.add_argument("--gate", choices=["meanw", "ew", "cert"], default="meanw",
                    help="meanw: Tanimoto on meanW (legacy; diverges for CO2). "
                         "ew: Spearman + clipped Pearson on the Boltzmann-weighted "
                         "insertion energy E_W (robust for polar guests)")
    ap.add_argument("--threshold", type=float, default=0.75,
                    help="gate threshold: Tanimoto for --gate meanw; SPEARMAN for "
                         "--gate ew (use ~0.95)")
    ap.add_argument("--ew-pearson", type=float, default=0.90,
                    help="--gate ew only: clipped-Pearson threshold")
    ap.add_argument("--ew-clip", nargs=2, type=float, default=[2.0, 98.0],
                    help="--gate ew only: percentile clip for the Pearson check")
    ap.add_argument("--cert-support", default="auto",
                    help="--gate cert: certificate support rule passed to widom_certificate.py: "
                         "'eads:K' (the adsorption-possible voxels: count > 0, meanW > 0 and E_W <= K Kelvin "
                         "in both members; the rule for scan|stratified — E_ads is a certification parameter, "
                         "theta stays the generation one), 'all' (every voxel with count > 0 and meanW > 0 in "
                         "both members) or 'deepestQ' (legacy quantile rule, e.g. deepest20 = the MC "
                         "production-wave rule, for mc grids only). Default 'auto' = eads:0 for --method "
                         "scan|stratified, deepest20 for --method mc. Recorded in widom.json as cert_support "
                         "(+ cert_support_eads, cert_support_jaccard)")
    ap.add_argument("--cert-quantile", type=float, default=None,
                    help="LEGACY (mc grids): same as --cert-support deepestQ (support = deepest this-many "
                         "%% of voxels by mean E_W); do not combine with --cert-support")
    ap.add_argument("--df-max", type=float, default=250.0,
                    help="--gate cert: max Boltzmann-weighted RMS betaF*kT disagreement [K]")
    ap.add_argument("--spacing", type=float, default=0.5)
    ap.add_argument("--seeds", default="1 999")
    ap.add_argument("--timeout", type=int, default=7200)
    ap.add_argument("--gpus", required=True)
    ap.add_argument("--bin", default="/home/nvidia/gRASPA/src_clean/nvc_main.x")
    ap.add_argument("--method", choices=["mc", "scan", "stratified"], default="mc",
                    help="Widom-grid generator: mc = production MC sampling (default, unchanged "
                         "behaviour); scan | stratified = the one-shot generators "
                         "(WidomEnergyGridMethod; cycles forced to 0; --trials = X per voxel; "
                         "the two seeds -> WidomEnergyGridSeed; escalation = rerun at 2X)")
    ap.add_argument("--trials", type=int, default=32,
                    help="scan|stratified: X trials per voxel (WidomEnergyGridTrials)")
    ap.add_argument("--threshold-k", type=float, default=None,
                    help="scan|stratified: WidomEnergyGridThreshold in KELVIN (default: off; "
                         "pilot policy runs theta-off first, 5000 K adopted later)")
    ap.add_argument("--scheme", choices=["fibonacci", "random"], default=None,
                    help="scan: WidomEnergyGridOrientationScheme (default: binary default, fibonacci)")
    ap.add_argument("--escalate-x", type=int, default=1,
                    help="scan|stratified: 2X reruns allowed when the pair gate fails (default 1)")
    ap.add_argument("--anchor-atom", default=None,
                    help="preflight: required pseudo-atom (name prefix) of atom 0 in every "
                         "multi-site .def of --input-dir (default: 'C' for CO2.def; others warn)")
    ap.add_argument("--temperature", type=float, default=None,
                    help="certificate temperature [K] for dF_K and the Boltzmann weights (default: the "
                         "`Temperature` line of --input-dir/simulation.input; cross-checked against the "
                         "scan/stratified sidecar's `temperature =` line)")
    a = ap.parse_args()
    log = lambda m: print(m, flush=True)
    # certificate support rule: --cert-quantile Q is the legacy spelling of --cert-support deepestQ;
    # 'auto' = eads:0 (adsorption-possible voxels, E_W <= 0 K) for the one-shot generators, deepest20 for mc
    if a.cert_quantile is not None:
        if a.cert_support != "auto":
            print("ERROR: give --cert-support or --cert-quantile, not both", file=sys.stderr); sys.exit(2)
        a.cert_support = f"deepest{a.cert_quantile:g}"
    if a.cert_support == "auto":
        a.cert_support = "deepest20" if a.method == "mc" else "eads:0"
    try:
        cert_rule, cert_q = parse_support(a.cert_support)
    except ValueError as e:
        print(f"ERROR: --cert-support: {e}", file=sys.stderr); sys.exit(2)
    if a.gate == "cert":
        if a.method == "mc" and cert_rule == "all":
            log("WARNING: --cert-support all on mc grids includes the binned repulsive shell (MC cannot remove "
                "walls); the MC production waves were certified with deepest20 — numbers are not comparable")
        if a.method == "mc" and cert_q is None:
            log(f"WARNING: --cert-support {cert_rule} on mc grids: the MC production waves were certified with "
                "deepest20 — numbers are not comparable across rules")
        if a.method != "mc" and cert_q is not None:
            log(f"WARNING: --cert-support {cert_rule} on {a.method} grids is the legacy quantile rule; the "
                "documented rule for the one-shot generators is 'eads:0' (user decision 2026-09-24)")
        if a.method != "mc" and cert_rule == "all":
            log(f"WARNING: --cert-support all on {a.method} grids scores the E_W > 0 boundary voxels in the unweighted "
                "T_wd; the documented rule is 'eads:0' (user decision 2026-09-24) — numbers are not comparable")
    preflight_defs(a.input_dir, a.anchor_atom, log)   # hard stop before any GPU is touched
    mofs = []
    for ln in open(a.mof_list):
        p = ln.split()
        if len(p) >= 4: mofs.append((p[0], (int(p[1]), int(p[2]), int(p[3]))))
    os.makedirs(a.out, exist_ok=True)
    todo = [(m, u) for m, u in mofs if not os.path.exists(f"{a.out}/{m}/DONE")]
    budget = (f"{a.method}: X={a.trials}/voxel, theta={'off' if a.threshold_k is None else str(a.threshold_k) + ' K'}"
              if a.method != "mc" else f"{a.samples} samples")
    tK = a.temperature if a.temperature is not None else input_temperature(open(os.path.join(a.input_dir, "simulation.input")).read())
    print(f"widom pairs: {len(todo)}/{len(mofs)} to run, {budget}, spacing {a.spacing} A, "
          f"T>={a.threshold}, certificate temperature {tK if tK is not None else '298 (template has no Temperature line)'} K, "
          f"certificate support {cert_rule}, gpus [{a.gpus}]", flush=True)
    cfg = dict(out=a.out, input_dir=a.input_dir, cif_dir=a.cif_dir, bin=a.bin,
               samples=a.samples, threshold=a.threshold, spacing=a.spacing,
               gate=a.gate, ew_pearson=a.ew_pearson, ew_clip=tuple(a.ew_clip),
               cert_support=cert_rule, cert_quantile=cert_q, df_max=a.df_max,
               method=a.method, trials=a.trials, threshold_k=a.threshold_k, scheme=a.scheme,
               escalate_x=a.escalate_x, temperature_k=a.temperature,
               seeds=[int(s) for s in a.seeds.split()], timeout=a.timeout,
               free=a.gpus.split(), lock=threading.Lock(), jl=threading.Lock())
    q = queue.Queue()
    for item in todo: q.put(item)
    def worker():
        while True:
            try: m, u = q.get_nowait()
            except queue.Empty: return
            try: run_one(cfg, m, u, log)
            except Exception as e: log(f"[{m}] FAILED: {type(e).__name__}: {e}")
            finally: q.task_done()
    nworkers = max(1, len(cfg["free"]) // 2)
    threads = [threading.Thread(target=worker) for _ in range(nworkers)]
    for t in threads: t.start()
    for t in threads: t.join()
    done = sum(1 for m, _ in mofs if os.path.exists(f"{a.out}/{m}/DONE"))
    print(f"widom wave complete: {done}/{len(mofs)} DONE -> {a.out}", flush=True)

if __name__ == "__main__":
    main()
