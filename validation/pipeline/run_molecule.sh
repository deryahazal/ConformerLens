#!/usr/bin/env bash
# Run every pipeline stage for one prepared molecule folder (see validation/README.md).
#   run_molecule.sh <molecule_dir> [threads] [maxcore_MB]
# Needs crest, xtb and ORCA (set ORCA to the full path of the orca binary, which parallel ORCA requires).
# Optional stages: set RUN_DLPNO=1 and/or RUN_MRRHO=1. Finished steps are skipped, so a run can be restarted.
set -uo pipefail
MOL="$(cd "$1" && pwd)"; THREADS="${2:-8}"; MAXCORE="${3:-3000}"
HERE="$(cd "$(dirname "$0")" && pwd)"; PY="${PYTHON:-python3}"; ORCA="${ORCA:-$(command -v orca)}"
export OMP_NUM_THREADS="$THREADS" OMP_STACKSIZE=2G
cd "$MOL" || exit 1
fail() { echo "$(date -u +%FT%TZ) $1" >> "$MOL/failed.txt"; echo "FAILED: $1" >&2; exit 1; }
retry() { "$@" || "$@"; }   # one retry with the same settings, as pre-registered

{ echo "date $(date -u +%FT%TZ)"; echo "host $(hostname)"; crest --version 2>/dev/null | grep -i version | head -1;
  xtb --version 2>/dev/null | grep -i version | head -1; echo "orca $ORCA"; } > versions.txt

if [ ! -s crest_conformers.xyz ]; then
  retry bash -c "crest start.xyz --gfn2 --ewin 6.0 -T $THREADS > crest.out 2>&1" || fail "crest"
fi
[ -s conformers.json ] || "$PY" "$HERE/stages.py" split "$MOL" || fail "split"

for c in conf_*/; do
  c="${c%/}"
  grep -q "molecular dipole" "$c/xtb.out" 2>/dev/null && continue
  ( cd "$c" && retry bash -c "xtb conf.xyz --gfn 2 > xtb.out 2>&1" ) || fail "xtb $c"
done

run_orca_stage() {
  local stage="$1"
  "$PY" "$HERE/stages.py" orca-inputs "$MOL" "$stage" "$THREADS" "$MAXCORE" > /dev/null || fail "inputs $stage"
  for c in $("$PY" -c "import json,sys; print(' '.join(json.load(open(sys.argv[1]))))" "${stage}_selected.json"); do
    grep -q "ORCA TERMINATED NORMALLY" "$c/$stage.out" 2>/dev/null && continue
    ( cd "$c" && retry bash -c "\"$ORCA\" $stage.inp > $stage.out 2>&1" ) || fail "$stage $c"
  done
}
run_orca_stage cheap_dipole
run_orca_stage prescreen
run_orca_stage reference
[ "${RUN_DLPNO:-0}" = 1 ] && run_orca_stage dlpno_optional
if [ "${RUN_MRRHO:-0}" = 1 ]; then
  for c in $("$PY" -c "import json,sys; print(' '.join(json.load(open(sys.argv[1]))))" reference_selected.json); do
    grep -qi "total free energy" "$c/hess.out" 2>/dev/null && continue
    ( cd "$c" && retry bash -c "xtb conf.xyz --gfn 2 --hess > hess.out 2>&1" ) || fail "mrrho $c"
  done
fi
echo "done $(date -u +%FT%TZ)" >> versions.txt
