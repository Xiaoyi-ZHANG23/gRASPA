#!/usr/bin/env python3
"""Widom-only convergence certificate for energy-grid ML inputs (no ads data needed).

A model user generates a replicate pair of Widom energy grids (two runs, distinct
nonzero seeds — see run_widom_pair.py) and runs this on the two run dirs. Everything
is computed from the pair itself:

  SUPPORT   the voxels the two gates are evaluated on (support rule, below).
  T_wd      Tanimoto of the well-depth field max(0,-E_W) on the support:
              T_wd = a.b / (a.a + b.b - a.b),  a = max(0,-E_W^A), b = max(0,-E_W^B)
            — the continuous (Bajusz/DeepAPD) Tanimoto, UNWEIGHTED: every support voxel
            counts by its well depth, so shallow voxels with large relative replicate noise
            pull it down. Structure criterion; default gate >= 0.98.
  dF_K      Boltzmann-weighted RMS replicate disagreement of betaF*kT [Kelvin] on the
            support, weight exp(-mean E_W / T). Magnitude criterion; default gate <= 250 K
            (~0.85 kT at 298 K).
  n_eff     (Σw)²/Σw² of the dF_K weights — how many voxels dF_K effectively rests on
            (recorded, not gated; a few-voxel dF_K is a few-voxel statistic).
  support_jaccard   |A∩B| / |A∪B| of the two members' INDIVIDUAL support masks (each member's
            own adsorption-possible set under the rule) — how well the two replicates agree on
            WHERE adsorption is possible (recorded, not gated; transparency requirement).

Do NOT gate on raw meanW Tanimoto (heavy-tailed for polar guests) or on Spearman
restricted to the support (range-restriction artifact).

SUPPORT RULE (--support; support_mask()). A voxel is DEFINED iff count > 0 AND meanW > 0
AND finite E_W in BOTH members: count = 0 is an unsampled / wall voxel, and count > 0 with
sum(W) = 0 (every trial wall- or threshold-censored, or W underflowed) has no E_W or betaF —
the writer prints the placeholders E_W = 0.0 / betaF = 50 (write_data.h), which are not data.
Three rules:

  eads:<K>   (DEFAULT eads:0, refining `all`) ENERGY-DEFINED support =
             the "adsorption-possible" voxels only: defined in both members AND E_W <= E_ads in
             BOTH members, E_ads in Kelvin (eads:0 = the attractive region E_W <= 0 K; eads:-500
             = wells deeper than 500 K, ...). This is the rule for the one-shot generators
             (scan / stratified). Rationale: the certificate should track
             the region where adsorption is possible, and the voxels `all` adds beyond it — the
             attractive/repulsive boundary shell at E_W > 0 that survived theta — carry
             negligible Boltzmann weight (dF_K is unchanged) but enter the UNWEIGHTED T_wd with
             a large relative replicate noise. Stricter cutoffs (-500 .. -2000 K) raise T_wd further but shrink
             the support to the deepest wells only — the default stays 0 K. E_ads is a
             CERTIFICATION parameter, not a generation parameter: theta (5000 K) still governs
             what the generator censors; E_ads only selects which grid voxels the pair is
             judged on. The rule name records the cutoff ('eads:0', 'eads:-500').
  all        (the earlier rule, kept selectable) support = every defined voxel:
             walls are removed by construction (count = 0), theta censors the repulsive
             shell, and the Boltzmann weight exp(-E_W/T) in dF_K concentrates the magnitude
             gate on the deep wells. Its T_wd, however, also scores the E_W > 0 boundary voxels.
  deepestQ   LEGACY (e.g. deepest20): support = the defined voxels whose replicate-mean E_W
             ranks among the lowest Q % of ALL voxels (undefined ranked last; stable argsort,
             ties by voxel index). This is the rule the MC production waves were certified with
             (Q = 20). It remains THE rule for MC-generated grids,
             which cannot remove walls: their repulsive shell is binned with finite betaF, and
             `all` would pull that shell (thousands of voxels of weight ~1 against ~e^10 for the
             wells) into the gates. Never compare numbers across rules.

The rule used is printed and returned (`support_rule`), and run_widom_pair.py records it in
widom.json; the scan/stratified sidecar's `se_rms_eads0_K` uses eads:0, its `se_rms_support_K`
`all` and its `se_rms_deepest20_K` the legacy rule, each with THIS support_mask() (A == B).

TEMPERATURE: dF_K and the Boltzmann weights use --temperature (default 298 K). Pass the
  run's actual `Temperature` (run_widom_pair.py reads it from the staged simulation.input).

Usage:
  python3 widom_certificate.py RUN_DIR_SEED_A RUN_DIR_SEED_B [--support eads:K|all|deepestQ]
          [--t-wd 0.98] [--df-max 250] [--temperature 298]
  (--quantile Q is the deprecated spelling of --support deepestQ.)
Exit code 0 = certified converged, 1 = not certified, 2 = unreadable inputs.
Examples:
  python3 widom_certificate.py out/MOF/s1 out/MOF/s999 --temperature 313          # one-shot pair, eads:0
  python3 widom_certificate.py out/MOF/s1 out/MOF/s999 --support eads:-500        # deeper wells only
  python3 widom_certificate.py mc/MOF/s1 mc/MOF/s999 --support deepest20         # MC pair, legacy rule
"""
import argparse, gzip, os, re, sys
import numpy as np

DEFAULT_SUPPORT = "eads:0"

def read_grid_cols(rundir):
    gd = os.path.join(rundir, "WidomEnergyGrid", "System_0")
    fs = [f for f in os.listdir(gd) if ".grid" in f]
    op = gzip.open if fs[0].endswith(".gz") else open
    rows = []
    with op(os.path.join(gd, fs[0]), "rt", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip(): continue
            c = ln.split()
            if len(c) >= 9:
                rows.append([float(x) if x != "?" else np.nan for x in c[3:9]])
    a = np.array(rows)
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3]   # count, meanW, betaF, E_W

def parse_support(support):
    """Normalise a support spec to (rule_name, quantile_or_None).
    Accepts 'eads:K' (K a number in Kelvin, e.g. eads:0, eads:-500 -> rule 'eads:<K:g>'), 'all',
    'deepestQ' (Q a number, e.g. deepest20), a bare number (legacy: the old `quantile` argument)
    or None (-> DEFAULT_SUPPORT). The E_ads of an 'eads:K' rule is recovered with support_eads()."""
    if support is None: support = DEFAULT_SUPPORT
    if isinstance(support, (int, float)) and not isinstance(support, bool):
        q = float(support)
        return f"deepest{q:g}", q
    s = str(support).strip().lower()
    if s == "all": return "all", None
    m = re.fullmatch(r"eads:([-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?)", s)
    if m:
        return f"eads:{float(m.group(1)):g}", None
    m = re.fullmatch(r"deepest(\d+(?:\.\d+)?)", s)
    if m:
        q = float(m.group(1))
        if not 0 < q <= 100: raise ValueError(f"support quantile out of (0,100]: {support}")
        return f"deepest{q:g}", q
    raise ValueError(f"unknown support rule {support!r}: use 'eads:K' (e.g. eads:0), 'all' or 'deepestQ' (e.g. deepest20)")

def support_eads(rule):
    """E_ads [K] of a normalised 'eads:K' rule name, None for the other rules."""
    m = re.fullmatch(r"eads:([-+]?[0-9.e+-]+)", str(rule))
    return float(m.group(1)) if m else None

def member_mask(c, m, e, support=DEFAULT_SUPPORT):
    """ONE member's own support mask under the rule (used for support_jaccard): defined voxels of
    this member (count > 0, meanW > 0, finite E_W), restricted to E_W <= E_ads under 'eads:K', or to
    the member's own lowest-Q % E_W ranking under 'deepestQ' (undefined ranked last)."""
    rule, q = parse_support(support)
    defined = (c > 0) & (m > 0) & np.isfinite(e)
    if rule == "all":
        return defined
    ea = support_eads(rule)
    if ea is not None:
        return defined & (e <= ea)
    n = int(q / 100.0 * e.size)
    mask = np.zeros(e.size, bool)
    mask[np.argsort(np.nan_to_num(np.where(defined, e, np.nan), nan=1e9), kind="stable")[:n]] = True
    return mask & defined

def support_mask(cA, mA, eA, cB, mB, eB, support=DEFAULT_SUPPORT):
    """THE support rule, shared by certify() and by the generator's sidecar (VDW_Coulomb.cu
    se_rms_eads0_K = 'eads:0', se_rms_support_K = 'all', se_rms_deepest20_K = 'deepest20', each
    applied to one member with A == B). A voxel is DEFINED iff it is defined in both members
    (count > 0, meanW > 0, finite E_W — see the module docstring).
      'eads:K'   : support = the defined voxels with E_W <= K in BOTH members (energy-defined,
                   "adsorption-possible" set; DEFAULT eads:0).
      'all'      : support = the defined voxels.
      'deepestQ' : the defined voxels whose replicate-mean E_W ranks among the lowest Q % of ALL
                   voxels (undefined voxels ranked last; stable argsort, ties by voxel index).
    `support` may also be a bare number (legacy `quantile` argument = deepestQ).
    Returns (mask, Em) with Em = the replicate-mean E_W on defined voxels (nan elsewhere)."""
    rule, q = parse_support(support)
    defined = (cA > 0) & (cB > 0) & (mA > 0) & (mB > 0) & np.isfinite(eA) & np.isfinite(eB)
    Em = np.where(defined, 0.5 * (eA + eB), np.nan)
    if rule == "all":
        return defined, Em
    ea = support_eads(rule)
    if ea is not None:
        return defined & (eA <= ea) & (eB <= ea), Em
    n = int(q / 100.0 * Em.size)
    mask = np.zeros(Em.size, bool)
    mask[np.argsort(np.nan_to_num(Em, nan=1e9), kind="stable")[:n]] = True
    return mask & defined, Em

def jaccard(a, b):
    """|a∩b| / |a∪b| of two boolean masks (nan when both are empty)."""
    u = int(np.sum(a | b))
    return float(np.sum(a & b)) / u if u > 0 else float("nan")

def certify(dirA, dirB, support=DEFAULT_SUPPORT, t_wd_min=0.98, df_max=250.0, T=298.0, quantile=None):
    """Certificate of the pair (dirA, dirB). `support` = 'eads:K' (default eads:0) | 'all' |
    'deepestQ' | a number (legacy: deepestQ); `quantile=Q` is the deprecated keyword spelling of
    support='deepestQ'. Returns None when the grids are unreadable/mismatched, else a dict with
    support_rule, support_eads (K or None), support_voxels, support_jaccard (Jaccard of the two
    members' individual support masks under the rule; recorded, not gated), quantile (None unless
    deepestQ), T_wd, dF_K, n_eff, passed, T."""
    if quantile is not None: support = float(quantile)
    rule, q = parse_support(support)
    cA, mA, fA, eA = read_grid_cols(dirA)
    cB, mB, fB, eB = read_grid_cols(dirB)
    if eA.size != eB.size or eA.size == 0:
        return None
    ok, Em = support_mask(cA, mA, eA, cB, mB, eB, rule)
    jac = jaccard(member_mask(cA, mA, eA, rule), member_mask(cB, mB, eB, rule))
    a, b = np.maximum(0, -eA[ok]), np.maximum(0, -eB[ok])
    ab = float(np.dot(a, b)); den = float(np.dot(a, a) + np.dot(b, b)) - ab
    t_wd = ab / den if den > 0 else float("nan")
    okf = ok & np.isfinite(fA) & np.isfinite(fB)
    w = np.exp(-np.clip(Em[okf], -6000, 6000) / T)
    df = T * float(np.sqrt(np.sum(w * (fA[okf] - fB[okf]) ** 2) / w.sum())) if w.size else float("nan")
    n_eff = float(w.sum() ** 2 / np.sum(w * w)) if w.size else 0.0
    passed = t_wd >= t_wd_min and df <= df_max
    return dict(support_rule=rule, support_eads=support_eads(rule), support_voxels=int(ok.sum()),
                support_jaccard=round(jac, 4), quantile=q,
                T_wd=round(t_wd, 4), dF_K=round(df, 1), n_eff=round(n_eff, 1), passed=bool(passed), T=T)

def describe_rule(r):
    """Human-readable description of a certify() result's support rule."""
    if r["support_rule"] == "all":
        return "all non-wall voxels (count > 0 and meanW > 0 in both members)"
    if r.get("support_eads") is not None:
        return (f"adsorption-possible voxels (count > 0, meanW > 0 and E_W <= {r['support_eads']:g} K in both members; "
                "E_ads is a certification parameter, not a generation parameter)")
    return f"deepest {r['quantile']:g}% of voxels by mean E_W (legacy rule; MC grids)"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dirA"); ap.add_argument("dirB")
    ap.add_argument("--support", default=None,
                    help="support rule: 'eads:K' (DEFAULT eads:0; one-shot scan/stratified grids: every voxel with "
                         "count > 0, meanW > 0 and E_W <= K Kelvin in both members = the adsorption-possible region), "
                         "'all' (every voxel with count > 0 and meanW > 0 in both members) or 'deepestQ' (legacy, "
                         "e.g. deepest20: the MC production-wave rule)")
    ap.add_argument("--quantile", type=float, default=None,
                    help="DEPRECATED: same as --support deepestQ")
    ap.add_argument("--t-wd", type=float, default=0.98)
    ap.add_argument("--df-max", type=float, default=250.0)
    ap.add_argument("--temperature", type=float, default=298.0)
    a = ap.parse_args()
    if a.support is not None and a.quantile is not None:
        print("ERROR: give --support or --quantile, not both"); sys.exit(2)
    support = a.support if a.quantile is None else float(a.quantile)
    try:
        r = certify(a.dirA, a.dirB, support, a.t_wd, a.df_max, a.temperature)
    except ValueError as e:
        print(f"ERROR: {e}"); sys.exit(2)
    if r is None:
        print("ERROR: grids unreadable or mismatched"); sys.exit(2)
    print(f"support: {r['support_rule']} = {describe_rule(r)}: {r['support_voxels']:,} voxels; "
          f"support_jaccard = {r['support_jaccard']:.4f} (members' individual masks; not gated); n_eff = {r['n_eff']:g}; T = {r['T']:g} K")
    print(f"T_wd  = {r['T_wd']:.4f}  (gate >= {a.t_wd}; unweighted Tanimoto of max(0,-E_W) on the support)")
    print(f"dF_K  = {r['dF_K']:.1f} K (gate <= {a.df_max:g} K)")
    print("CERTIFIED CONVERGED" if r["passed"] else "NOT CERTIFIED")
    sys.exit(0 if r["passed"] else 1)

if __name__ == "__main__":
    main()
