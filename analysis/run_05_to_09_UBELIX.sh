#!/bin/bash
# Submits 05 to 09 on UBELIX as a chain of Slurm jobs; each job starts once the one it depends on
# has finished successfully (an array job: all of its tasks):
#   05 -> 06 -> 07 -> 08 and 09
# If a job fails, the jobs waiting for it are cancelled; fix the problem and submit again,
# finished outputs of 06 to 09 are skipped.
#
# Run from the project root:
#   bash analysis/run_05_to_09_UBELIX.sh           # keeps finished outputs of 06 to 09
#   bash analysis/run_05_to_09_UBELIX.sh --fresh   # deletes them first, so everything is recomputed
#                                                  # (needed after changing the Rn or PCWD method)
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p ubelix_logs

if [[ "${1:-}" == "--fresh" ]]; then
  if [[ -n "$(squeue -u "$USER" -h)" ]]; then
    echo "You have jobs queued or running, wait for them or cancel them first (squeue -u $USER)" >&2
    exit 1
  fi
  echo "Deleting outputs of 06 to 09 in data/netradiation_sim, data/pcwd, data/pcwd_annmax, data/pcwd_maxlen"
  rm -f data/netradiation_sim/*.nc data/netradiation_sim/*.nc.tmp \
        data/pcwd/*.nc data/pcwd/*.nc.tmp data/pcwd/*.rds \
        data/pcwd_annmax/*.nc data/pcwd_annmax/*.nc.tmp \
        data/pcwd_maxlen/*.nc data/pcwd_maxlen/*.nc.tmp
fi

# submit one script, optionally after job $2; prints the job id
submit() {
  local dep=()
  [[ -n "${2:-}" ]] && dep=(--dependency=afterok:"$2" --kill-on-invalid-dep=yes)
  local id
  id=$(sbatch --parsable ${dep[@]+"${dep[@]}"} "analysis/$1")
  echo "${id%%;*}"                                # --parsable may add ";cluster"
}

j05=$(submit 05_model_Rn_UBELIX.R)
j06=$(submit 06_simulate_Rn_UBELIX.R "$j05")
j07=$(submit 07_apply_pcwd_UBELIX.R  "$j06")
j08=$(submit 08_get_pcwd_annmax_UBELIX.R "$j07")
j09=$(submit 09_get_pcwd_maxlen_UBELIX.R "$j07")

echo "Submitted: 05 = $j05, 06 = $j06, 07 = $j07, 08 = $j08, 09 = $j09"
echo "Check with: squeue -u $USER"
