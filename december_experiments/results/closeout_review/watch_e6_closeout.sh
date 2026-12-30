#!/usr/bin/env bash
# Read-only watcher for the existing writer. Does not start, stop, or change any simulation.
set -euo pipefail
cd "$(dirname "$0")/.."
while :; do
  # Wait for successful runner/report completion (exit marker is written after figure generation).
  if [[ -f active_e6_20261223_225839.exit ]]; then
    test "$(cat active_e6_20261223_225839.exit)" = 0 || { echo "Approved runner/report exited nonzero; inspect original log"; exit 1; }
    break
  fi
  if ! flock -n resume_active.lock -c true; then sleep 15; continue; fi
  # If the prior job's session reset, do not silently relaunch work.
  echo "Writer lock free and expected exit marker absent; inspect before continuing."
  exit 2
done
../.venv311/bin/python e9/verify_checkpoint.py > closeout_review/integrity_final.log
../.venv311/bin/python closeout_e6.py
