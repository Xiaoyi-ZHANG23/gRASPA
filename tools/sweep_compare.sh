#!/usr/bin/env bash
# tools/sweep_compare.sh — V0 "surgical-OFF" byte-identity gate between two gRASPA binaries.
#
# PURPOSE
#   Prove that a source change leaves every existing run byte-identical when its new keywords are
#   absent (ENERGY_GRIDS.md "Surgical-OFF invariant"). The standard
#   Examples are copied into a scratch work dir twice (ref/ and new/), each copy is run with its
#   binary through Examples/run_designated_folders.py (GRASPA_BIN selects the binary, GRASPA_FOLDERS
#   the subset — the shipped example driver itself is the runner), then every regular file the runs
#   left behind is compared. output.txt is compared after dropping the process-identity lines
#   gRASPA prints — wall-clock timings ("... took N secs", "[seconds]"), the end-of-run memory
#   block ("Total Program Size" ... "Data + Stack", which shifts by a few MB when the binary
#   grows) and the argv[0] path echoed in front of "GENERAL SIMULATION SETUP" — and nothing
#   else; every other file (grids, cubes, raw dumps, result files, ...) must match byte for byte.
#
# INPUTS
#   $1 REF_BIN   pre-change binary (e.g. /path/to/reference/nvc_main.x)
#   $2 NEW_BIN   candidate binary built from the changed tree (build it OUTSIDE the tree, e.g. in
#                your scratchpad, so the tree carries no artifacts)
#   $3 WORKDIR   scratch dir for the copies and results (created; default: mktemp -d)
#   env SWEEP_FOLDERS     Examples folders to run, space separated. A token FOLDER@KEY=VALUE copies
#                         FOLDER to FOLDER__KEY_VALUE and appends the line "KEY VALUE" to its
#                         simulation.input — a keyword-PRESENT variant (the pre-change binary ignores
#                         unknown keywords, so "@WidomEnergyGridMethod=mc" must also be CONSTANT).
#                         default: "CO2-MFI Henrys_coefficient Tail-Correction WidomEnergyGrid
#                                   WidomEnergyGrid@WidomEnergyGridMethod=mc"
#   env SWEEP_MAX_CYCLES  cap applied to NumberOf{Initialization,Equilibration,Production}Cycles in
#                         the copies (byte identity is a property of the code path, not of the run
#                         length; the shipped Henrys_coefficient has 1e7 cycles). default 2000;
#                         0 = run every example exactly as shipped.
#   env SWEEP_MANIFEST    file of paths (relative to Examples/) EXPECTED to differ, one per line.
#                         default: empty manifest — nothing may differ (the V0 requirement).
#   env SWEEP_GPU         CUDA_VISIBLE_DEVICES for the runs (default 0; runs are sequential)
#   env SWEEP_EXAMPLES    Examples dir to copy from (default: <this repo>/Examples)
#   env SWEEP_SKIP_RUN    1 = do not stage or run anything; re-compare the run trees already in
#                         WORKDIR (e.g. after adjusting the manifest). default 0
#
# OUTPUTS
#   WORKDIR/ref/Examples/<case>/..., WORKDIR/new/Examples/<case>/...   the two run trees
#   WORKDIR/{ref,new}/driver.log                                        run_designated_folders.py logs
#   WORKDIR/verdict.txt   one line per compared file: CONSTANT | DIFF | MISSING-IN-REF | MISSING-IN-NEW
#   exit 0  iff every file outside the manifest is CONSTANT and every manifest file is DIFF
#   exit 1  otherwise (each violation is printed as "UNEXPECTED ...");  exit 2 = usage/setup error
#
# EXAMPLE (V0 for the gridgen tree, reference = the production build)
#   tools/sweep_compare.sh /path/to/reference/nvc_main.x \
#       "$SCRATCH/build_v0/nvc_main_gridgen_v0.x" "$SCRATCH/v0_sweep"
set -euo pipefail

REF_BIN=${1:?usage: sweep_compare.sh REF_BIN NEW_BIN [WORKDIR]}
NEW_BIN=${2:?usage: sweep_compare.sh REF_BIN NEW_BIN [WORKDIR]}
WORKDIR=${3:-$(mktemp -d)}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
EXAMPLES=${SWEEP_EXAMPLES:-$HERE/../Examples}
FOLDERS=${SWEEP_FOLDERS:-"CO2-MFI Henrys_coefficient Tail-Correction WidomEnergyGrid WidomEnergyGrid@WidomEnergyGridMethod=mc"}
MAXCYC=${SWEEP_MAX_CYCLES:-2000}
MANIFEST=${SWEEP_MANIFEST:-}
GPU=${SWEEP_GPU:-0}
SKIP_RUN=${SWEEP_SKIP_RUN:-0}

for b in "$REF_BIN" "$NEW_BIN"; do
  [ -x "$b" ] || { echo "not an executable binary: $b" >&2; exit 2; }
done
# the driver runs each case from ITS directory: a relative binary path would resolve there (and fail
# silently as MISSING-IN-NEW for every output), so resolve both to absolute paths first
REF_BIN=$(readlink -f "$REF_BIN"); NEW_BIN=$(readlink -f "$NEW_BIN")
[ -f "$EXAMPLES/run_designated_folders.py" ] || { echo "no run_designated_folders.py in $EXAMPLES" >&2; exit 2; }
if [ -n "$MANIFEST" ] && [ ! -f "$MANIFEST" ]; then echo "manifest not found: $MANIFEST" >&2; exit 2; fi
mkdir -p "$WORKDIR"

# 1. stage: copy each requested example (plus keyword-present variants) into ref/ and new/, identically
names=()
if [ "$SKIP_RUN" = 1 ]; then
  [ -d "$WORKDIR/ref/Examples" ] && [ -d "$WORKDIR/new/Examples" ] || { echo "SWEEP_SKIP_RUN=1 but no run trees in $WORKDIR" >&2; exit 2; }
  echo "compare-only: re-using the run trees in $WORKDIR"
  FOLDERS=""
fi
for tok in $FOLDERS; do
  src=${tok%%@*}; name=$src; extra=""
  if [ "$tok" != "$src" ]; then
    kv=${tok#*@}; extra="${kv%%=*} ${kv#*=}"; name="${src}__${kv%%=*}_${kv#*=}"
  fi
  [ -d "$EXAMPLES/$src" ] || { echo "missing example folder: $EXAMPLES/$src" >&2; exit 2; }
  for side in ref new; do
    dst="$WORKDIR/$side/Examples/$name"
    rm -rf "$dst"; mkdir -p "$dst"; cp -r "$EXAMPLES/$src/." "$dst/"
    # never compare stale artifacts a developer left in the source example
    rm -rf "$dst/output.txt" "$dst/AllData" "$dst/FirstBead" "$dst/Lambda" "$dst/Movies" "$dst/Restart" \
           "$dst/TMMC" "$dst/DensityGrid" "$dst/WidomEnergyGrid" "$dst/EnergyGrid"
    if [ -n "$extra" ]; then printf '\n%s\n' "$extra" >> "$dst/simulation.input"; fi
    if [ "$MAXCYC" -gt 0 ]; then
      awk -v cap="$MAXCYC" '$1 ~ /^NumberOf(Initialization|Equilibration|Production)Cycles$/ && $2+0 > cap { $2 = cap } { print }' \
          "$dst/simulation.input" > "$dst/simulation.input.tmp" && mv "$dst/simulation.input.tmp" "$dst/simulation.input"
    fi
  done
  names+=("$name")
done

# 2. run: the shipped example driver is the runner
run_side() {
  local side=$1 bin=$2
  ( cd "$WORKDIR/$side/Examples" && \
    CUDA_VISIBLE_DEVICES="$GPU" GRASPA_BIN="$bin" GRASPA_FOLDERS="${names[*]}" \
    python3 run_designated_folders.py > "$WORKDIR/$side/driver.log" 2>&1 )
}
echo "ref: $REF_BIN"
echo "new: $NEW_BIN"
if [ "$SKIP_RUN" != 1 ]; then
  cp "$EXAMPLES/run_designated_folders.py" "$WORKDIR/ref/Examples/"
  cp "$EXAMPLES/run_designated_folders.py" "$WORKDIR/new/Examples/"
  echo "cases: ${names[*]}   (cycle cap $MAXCYC, GPU $GPU, workdir $WORKDIR)"
  t0=$(date +%s)
  run_side ref "$REF_BIN"
  run_side new "$NEW_BIN"
  echo "runs took $(( $(date +%s) - t0 )) s"
fi

# 3. compare every file either side produced; output.txt modulo process-identity lines
#    (timings, the end-of-run memory block, the argv[0] echo on the first banner line)
strip_timing() {
  sed -e 's|^.*------------------GENERAL SIMULATION SETUP|------------------GENERAL SIMULATION SETUP|' "$1" \
  | grep -v -i -E 'took|\[seconds\]|^Total Program Size:|^Resident Set Size:|^Shared Pages:|^Text \(code\):|^Data \+ Stack:' || true
}
: > "$WORKDIR/verdict.txt"
{ (cd "$WORKDIR/ref/Examples" && find . -type f -not -name 'run_designated_folders.py');
  (cd "$WORKDIR/new/Examples" && find . -type f -not -name 'run_designated_folders.py'); } \
  | sed 's|^\./||' | sort -u | while read -r rel; do
  r="$WORKDIR/ref/Examples/$rel"; n="$WORKDIR/new/Examples/$rel"
  if   [ ! -f "$r" ]; then v=MISSING-IN-REF
  elif [ ! -f "$n" ]; then v=MISSING-IN-NEW
  elif [ "$(basename "$rel")" = output.txt ]; then
    if cmp -s <(strip_timing "$r") <(strip_timing "$n"); then v=CONSTANT; else v=DIFF; fi
  elif cmp -s "$r" "$n"; then v=CONSTANT; else v=DIFF; fi
  echo "$v $rel" >> "$WORKDIR/verdict.txt"
done

# 4. verdict against the manifest (empty manifest = nothing may differ)
fail=0
while read -r v rel; do
  expected=0
  if [ -n "$MANIFEST" ] && grep -qxF "$rel" "$MANIFEST"; then expected=1; fi
  if [ $expected -eq 1 ] && [ "$v" != DIFF ];     then echo "UNEXPECTED $v (manifest expects DIFF): $rel"; fail=1; fi
  if [ $expected -eq 0 ] && [ "$v" != CONSTANT ]; then echo "UNEXPECTED $v: $rel"; fail=1; fi
done < "$WORKDIR/verdict.txt"
nconst=$(grep -c '^CONSTANT' "$WORKDIR/verdict.txt" || true)
ntot=$(wc -l < "$WORKDIR/verdict.txt")
if [ "$ntot" -eq 0 ]; then echo "V0 FAIL: no files produced (see $WORKDIR/*/driver.log)"; exit 1; fi
if [ $fail -eq 0 ]; then
  echo "V0 PASS: $nconst/$ntot files CONSTANT (manifest: ${MANIFEST:-empty}) -> $WORKDIR/verdict.txt"
else
  echo "V0 FAIL -> $WORKDIR/verdict.txt"
fi
exit $fail
