#!/bin/bash
# Frequency jobs with H mass 2.0141 (D2O), 30 cores each, at most NLANES at a time.
# Usage: ./submit_lanes.sh [NLANES]     (default 3 -> 90 cores)
cd "$(dirname "$0")"
NL=${1:-3}
ids=(22 4 10 1 13 19 7 41 24 39 35 27 44 33 36 20 45 40)
declare -a last
for k in "${!ids[@]}"; do
  id=${ids[$k]}
  lane=$((k % NL))
  tag=$(printf "config_%05d" "$id")
  name=$(ls "$tag/freq"/*.sjob | head -1)
  name=$(basename "$name" .sjob)
  dep=""
  [ -n "${last[$lane]}" ] && dep="--dependency=afterany:${last[$lane]}"
  jid=$(cd "$tag/freq" && sbatch --parsable $dep "$name.sjob") || { echo "submit failed: $tag"; exit 1; }
  last[$lane]=$jid
  echo "lane $((lane+1)): $tag  job $jid"
done
