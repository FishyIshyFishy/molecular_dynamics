#!/bin/bash
# Measure simulation speed for one core count, using the production settings of a run
# whose "equil" stage has finished. Runs 60 ps and reports ns/day.
#
#   sbatch -n 1  -c 8 -D <run_dir> scripts/benchmark.sh     # 8 cores
#   sbatch -n 16 -c 1 -D <run_dir> scripts/benchmark.sh     # 16 cores
#   sbatch -n 32 -c 1 -D <run_dir> scripts/benchmark.sh     # 32 cores
#
#SBATCH -A chen4116
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -t 00:20:00
#SBATCH -J bench
#SBATCH -o bench-%j.out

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
tag=bench_${RANKS}x${THREADS}

mpirun -np 1 gmx_mpi grompp -f prod.mdp -c equil.gro -p topol.top -o $tag.tpr -po $tag.mdout.mdp > $tag.grompp.log 2>&1
# -resethway: time only the second half, after GROMACS has finished tuning itself
mpirun -np $RANKS --map-by slot:PE=$THREADS --bind-to core gmx_mpi mdrun -ntomp $THREADS \
    -s $tag.tpr -deffnm $tag -nsteps 30000 -resethway -noconfout > $tag.mdrun.log 2>&1
echo "$((RANKS * THREADS)) cores ($RANKS ranks x $THREADS threads): $(grep '^Performance' $tag.log | awk '{print $2}') ns/day"
