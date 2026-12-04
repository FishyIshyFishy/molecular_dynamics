#!/bin/bash
# Run every stage listed in stages.txt of a run directory, in order, with GROMACS.
#
#   sbatch -D <run_dir> scripts/run_md.sh                 # 8 cores (default)
#   sbatch -n 16 -c 1 -D <run_dir> scripts/run_md.sh      # 16 cores
#
# Cores used = n * c. For up to 8 cores use -n 1 -c 8. For more, use -n <cores> -c 1.
# The script can be resubmitted: finished stages are skipped and an unfinished stage
# continues from its checkpoint (a file GROMACS writes every 15 minutes with the full state).
#
#SBATCH -A chen4116
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH -t 08:00:00
#SBATCH -J sbo
#SBATCH -o slurm-%j.out

set -euo pipefail

if [[ -n "${CONDA_PREFIX:-}" ]]; then
    echo "A conda environment is active. Run 'conda deactivate' until none is, then submit again." >&2
    exit 1
fi
module purge
module load gcc/12.2.0 openmpi/4.1.4 gromacs/2022.3

RANKS=${SLURM_NTASKS:-1}
THREADS=${SLURM_CPUS_PER_TASK:-1}
export OMP_NUM_THREADS=$THREADS
HOURS=${HOURS:-7.8}   # stop cleanly before the 8 h time limit; change together with -t

GMX="mpirun -np 1 gmx_mpi"
MDRUN="mpirun -np $RANKS --map-by slot:PE=$THREADS --bind-to core gmx_mpi mdrun -ntomp $THREADS"

prev=conf
for stage in $(cat stages.txt); do
    if [[ -f $stage.gro ]]; then      # GROMACS writes <stage>.gro only when the stage has finished
        prev=$stage
        continue
    fi
    echo "=== $stage: starting from $prev.gro ($(date))"
    if [[ ! -f $stage.tpr ]]; then    # grompp combines settings, coordinates and topology into one run file
        $GMX grompp -f $stage.mdp -c $prev.gro -p topol.top -o $stage.tpr -po $stage.mdout.mdp
    fi
    left=$(echo "$HOURS - $SECONDS / 3600" | bc -l)
    $MDRUN -deffnm $stage -cpi $stage.cpt -maxh $left
    if [[ ! -f $stage.gro ]]; then
        echo "=== $stage is not finished (time limit reached). Submit again to continue."
        exit 0
    fi
    grep -H "^Performance" $stage.log || true
    prev=$stage
done

# Density over time for the production stage, as a text file
echo Density | $GMX energy -f prod.edr -o density.xvg > /dev/null 2>&1
echo "=== all stages finished ($(date))"
