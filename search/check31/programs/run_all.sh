#!/bin/bash
# Runs the programs of this folder, four at a time: ./run_all.sh [first stage] [last stage]. About 30 minutes for all stages.
# Stage 1 makes data that is not stored here, stage 2 runs the exact proofs, stage 3 compares the rows with direct values, stage 4 makes the table.
# jobs.txt lists every command: stage|directory|log file|command. The exit code of each command is printed.
cd "$(dirname "$0")" || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
job() {
  IFS='|' read -r _ dir log cmd <<< "$1"
  cd "$dir" || exit 1
  mkdir -p "$(dirname "$log")"
  bash -c "$cmd" > "$log" 2>&1
  local status=$?
  echo "exit $status $dir $log $SECONDS s"
  return "$status"
}
export -f job
for stage in $(seq "${1:-1}" "${2:-4}"); do
  grep "^$stage|" jobs.txt | tr '\n' '\0' | xargs -0 -P 4 -n 1 bash -c 'job "$0"' || exit 1
done
