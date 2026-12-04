#!/bin/bash
# Submit one job per survey run that is not finished and not already in the queue.
#
#   bash scripts/submit_survey.sh neat40       # only runs whose name starts with "neat40" (2 jobs, 16 cores)
#   bash scripts/submit_survey.sh mix          # only the mixtures (2 jobs, 40 cores)
#   bash scripts/submit_survey.sh              # everything (4 jobs, 56 cores)
#   QOS=standby HOURS=3.8 bash scripts/submit_survey.sh   # standby queue: idle cores from the whole cluster,
#                                                         # 4 h per job, can wait a long time to start
#
# Run it again after jobs end to continue any run that hit the time limit.

ROOT=${SURVEY_ROOT:-$RCAC_SCRATCH/sbo_md/charmm}
QOS=${QOS:-normal}
HERE=$(cd "$(dirname "$0")" && pwd)

for dir in "$ROOT"/${1:-}*/; do
    name=$(basename "$dir")
    if [[ -f $dir/prod.gro ]]; then echo "$name: finished"; continue; fi
    if squeue -u "$USER" -h -o %j | grep -qx "$name"; then echo "$name: already in the queue"; continue; fi
    case $name in
        mix40*) cores="-n 32 -c 1" ;;   # about 27,000 atoms; CHARMM: 94 ns/day on 32 cores, 60 on 16
        *)      cores="-n 1 -c 8"  ;;   # under 10,000 atoms
    esac
    echo -n "$name: "
    limit=""; [[ $QOS == standby ]] && limit="-t 04:00:00"
    sbatch --qos="$QOS" $limit $cores -J "$name" -D "$dir" "$HERE/run_md.sh"
done
