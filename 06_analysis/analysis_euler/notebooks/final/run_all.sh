#!/usr/bin/env bash
set -euo pipefail

# Run all generate*.sh scripts in parallel
# (non-recursive: only in current directory)
for script in ./generate*.sh; do
  [ -f "$script" ] || continue  # skip if no match
  echo "Running $script ..."
  bash "$script" &
done

wait
echo "All generate*.sh scripts completed."