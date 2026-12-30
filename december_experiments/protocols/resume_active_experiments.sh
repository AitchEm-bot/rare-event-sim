#!/usr/bin/env bash
# Recovery helper for an executor reset; do not call while manual writers live.
# Usage: bash phase2/resume_active_experiments.sh --check
#        bash phase2/resume_active_experiments.sh --resume-stopped
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT="$PWD"
MODE=${1:---check}
if [[ ! -x .venv311/bin/python ]]; then
    mkdir -p /home/agent/.local/share/uv/python
    tar -xzf runtime_restore/cpython-3.11.9-linux-x86_64-gnu.tar.gz -C /home/agent/.local/share/uv/python
fi
PY="$ROOT/.venv311/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
"$PY" --version
"$PY" phase2/e9/verify_checkpoint.py
[[ "$MODE" == --check ]] && exit 0
[[ "$MODE" == --resume-stopped ]] || { echo "Unknown mode" >&2; exit 2; }
# A separate lock ensures that this helper cannot be launched twice.
# It is not a substitute for verifying that older manual jobs stopped.
exec 9>"$ROOT/phase2/resume_active.lock"
flock -n 9 || { echo "Recovery helper already running" >&2; exit 3; }
STAMP="$(date +%Y%m%d_%H%M%S)"
remaining() { find "$ROOT/phase2/$1/raw" -name 'rep_*.parquet' 2>/dev/null | wc -l; }
do_e6() {
    cd "$ROOT/digital_twin_kidney-main"
    # The report requires the runner's successful exit marker. If the previous
    # executor stopped after the last atomic file but before validating the
    # full grid, the resume runner with zero missing jobs validates it again.
    local marker="$ROOT/phase2/e6_full.exit"
    if [[ $(remaining e6_full) -lt 1500 || ! -f "$marker" || $(cat "$marker" 2>/dev/null || true) != 0 ]]; then
      # Only generate a success marker after the actual runner succeeds.
      "$PY" scripts/run_e6_full.py --e5 ../phase2/e5_full --pilot ../phase2/e6_pilot --out ../phase2/e6_full --workers 4 --approved-full --resume || return $?
      printf '0\n' > "$marker.tmp"
      mv "$marker.tmp" "$marker"
    fi
    "$PY" scripts/report_e6_full.py --e5 ../phase2/e5_full --pilot ../phase2/e6_pilot --run ../phase2/e6_full || return $?
    # Optional draft figure generation runs only after successful full report.
    if [[ -f "$ROOT/phase6/plot_e6_decisions.py" ]]; then
      "$PY" "$ROOT/phase6/plot_e6_decisions.py"
    fi
}
do_variants() {
    cd "$ROOT/bj_extensions"
    # The runner validates companion-file completeness, not just raw count.
    "$PY" scripts/run_bj_variant_pilot.py --out ../phase2/e1_e2_e8_pilot --workers 3 --resume
    "$PY" ../phase2/summarize_variant_pilot.py
}
do_e4() {
    cd "$ROOT/bj_fixed_grid"
    if [[ $(remaining e4/pilot) -lt 40 ]]; then
      "$PY" scripts/run_grid.py --grid configs/bj_e4.yaml --out ../phase2/e4/pilot --workers 1
    fi
    "$PY" scripts/make_report.py --run ../phase2/e4/pilot
}
do_validation() {
    cd "$ROOT/bj_extensions"
    if [[ $(remaining validation_pilot) -lt 20 ]]; then
      "$PY" scripts/bj_validation_pilot.py --out ../phase2/validation_pilot --resume
    fi
    if [[ $(remaining validation_pilot_extend) -lt 20 ]]; then
      args=()
      [[ ! -f ../phase2/validation_pilot_extend/run_spec.json ]] || args+=(--resume)
      "$PY" scripts/bj_validation_extend.py --prior ../phase2/validation_pilot --out ../phase2/validation_pilot_extend "${args[@]}"
    fi
    "$PY" ../phase2/summarize_validation_combined.py
}
launch() {
    local label=$1 fn=$2
    (
      set +e
      (set -e; "$fn")
      result=$?
      echo "$result" > "$ROOT/phase2/${label}_${STAMP}.exit"
      exit "$result"
    ) > "$ROOT/phase2/${label}_${STAMP}.log" 2>&1 &
    PIDS+=("$!")
}
PIDS=()
launch active_e6 do_e6
launch active_variants do_variants
launch active_e4 do_e4
launch active_validation do_validation
printf 'Recovery jobs: %s; log stamp: %s\n' "${PIDS[*]}" "$STAMP"
rc=0
for pid in "${PIDS[@]}"; do wait "$pid" || rc=1; done
exit "$rc"
