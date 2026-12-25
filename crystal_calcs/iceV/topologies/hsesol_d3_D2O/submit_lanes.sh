#!/bin/bash
# Frequency jobs with H mass 2.0141 (D2O), 30 cores each, at most NLANES at a time.
# Usage: ./submit_lanes.sh [NLANES]     (default 3 -> 90 cores)
#        ./submit_lanes.sh 3 225 325 180 161   (selected ids only)
cd "$(dirname "$0")"
NL=${1:-3}
# ordered by Boltzmann weight (108 K, H2O energies, among the 35 symmetric topologies)
ids=(225 325 180 161 343 228 332 330)
[ $# -gt 1 ] && ids=("${@:2}")
declare -a last
k=0
for id in "${ids[@]}"; do
  lane=$((k % NL))
  tag=$(printf "config_%05d" "$id")
  name=$(ls "$tag/freq"/*.sjob | head -1)
  name=$(basename "$name" .sjob)
  if [ -e "$tag/freq/$name.out" ]; then echo "$tag: output exists - skipped"; continue; fi
  dep=""
  [ -n "${last[$lane]}" ] && dep="--dependency=afterany:${last[$lane]}"
  jid=$(cd "$tag/freq" && sbatch --parsable $dep "$name.sjob") || { echo "submit failed: $tag"; exit 1; }
  last[$lane]=$jid
  echo "lane $((lane+1)): $tag  job $jid"
  k=$((k+1))
done
