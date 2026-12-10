#!/bin/bash
# Ice V: remaining frequency jobs, ordered by Boltzmann weight (108 K), 30 cores each,
# at most NLANES jobs at the same time (default 3 lanes = 90 cores, i.e. below 100).
#   325 (w 0.24), 343 (0.027), 332 (0.013), 330 (0.012) -> with the 21 finished topologies
#   these give > 99.9 % of the Boltzmann weight; the other topologies (w < 0.0002) are not needed.
# Each lane is a chain (--dependency=afterany), so a failed job does not block its lane.
# Output of a cancelled earlier run is moved to freq/cancelled_run1/ first.
#
# Usage:  ./submit_remaining.sh            (3 lanes, ids 325 343 332 330)
#         ./submit_remaining.sh 2          (2 lanes = 60 cores)
#         ./submit_remaining.sh 3 325 343  (selected ids)
cd "$(dirname "$0")"
NL=${1:-3}
shift
ids=("$@")
[ ${#ids[@]} -eq 0 ] && ids=(325 343 332 330)
declare -a last
k=0
for id in "${ids[@]}"; do
  tag=$(printf "config_%05d" "$id")
  name=$(printf "v_c%05d" "$id")
  if grep -q "EEEEEEEEEE TERMINATION" "$tag/freq/$name.out" 2>/dev/null; then echo "$tag: already finished - skipped"; continue; fi
  if ! grep -q "OPT END - CONVERGED" "$tag/opt/$name.out" 2>/dev/null; then echo "$tag: optimisation not converged - skipped"; continue; fi
  if ls "$tag"/freq/*.out >/dev/null 2>&1; then
    mkdir -p "$tag/freq/cancelled_run1"
    mv "$tag"/freq/*.out "$tag"/freq/*_inp.gui "$tag/freq/cancelled_run1/" 2>/dev/null
  fi
  lane=$((k % NL))
  dep=""
  [ -n "${last[$lane]}" ] && dep="--dependency=afterany:${last[$lane]}"
  jid=$(cd "$tag/freq" && sbatch --parsable $dep "$name.sjob") || { echo "submit failed: $tag"; exit 1; }
  last[$lane]=$jid
  echo "lane $((lane+1)): $tag  freq job $jid $dep"
  k=$((k+1))
done
