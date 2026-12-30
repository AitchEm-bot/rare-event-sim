#!/usr/bin/env bash
# Mock orchestration only; no simulation run or frozen-source edits.
set -euo pipefail
SOURCE="$(cd "$(dirname "$0")" && pwd)/resume_active_experiments.sh"
ROOT=$(mktemp -d)
trap 'rm -rf "$ROOT"' EXIT
mkdir -p "$ROOT/digital_twin_kidney-main" "$ROOT/phase2"
PY="$ROOT/mock_runner"
export MOCK_LOG="$ROOT/log" MOCK_RC=0
cat > "$PY" <<'PY'
#!/usr/bin/env bash
printf '%s\n' "$1" >> "$MOCK_LOG"
if [[ "$1" == scripts/run_e6_full.py ]]; then exit "$MOCK_RC"; fi
[[ $(cat ../phase2/e6_full.exit) == 0 ]]
PY
chmod +x "$PY"
eval "$(sed -n '/^do_e6() {/,/^}/p' "$SOURCE")"
remaining(){ echo "${MOCK_COUNT:-1500}"; }
# At full count with missing marker, re-run grid verification then report.
do_e6
test "$(cat "$ROOT/phase2/e6_full.exit")" == 0
test "$(wc -l < "$MOCK_LOG")" -eq 2
# At full count with valid marker, report only.
do_e6
test "$(wc -l < "$MOCK_LOG")" -eq 3
# Runner failure must not emit a success marker and must not run report.
rm "$ROOT/phase2/e6_full.exit"
export MOCK_RC=17 MOCK_COUNT=762
if do_e6; then echo 'Expected failure' >&2; exit 1; else test "$?" -eq 17; fi
test ! -e "$ROOT/phase2/e6_full.exit"
test "$(wc -l < "$MOCK_LOG")" -eq 4
echo 'PASS: missing marker recovers through runner success; completed marker skips execution; runner failure never reports success.'
