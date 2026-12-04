# SBO-10 in water: all-atom molecular dynamics

Simulations of ethoxylated soybean oil (Agnique SBO 10) in water, run with GROMACS on Negishi.

## Model molecule

A triglyceride with ethylene oxide (EO) units inserted at the three ester bonds:
glycerol–O–(CH2CH2O)n–C(=O)–fatty chain, with n = 3, 4, 3 (10 EO in total), linoleic chains on the
outer positions and an oleic chain in the middle. C77H140O16, 1322 g/mol, 233 atoms.
Its saponification number (127 mg KOH/g) matches the data sheet (approx. 125).
It has no OH groups, while the data sheet's hydroxyl value (approx. 42) implies about one per molecule.

## Force field: CHARMM

The molecule is assembled from two CHARMM parameter sets, the way CHARMM-GUI builds PEG-containing lipids:

| Part | CHARMM parameter set |
|---|---|
| glycerol and the 10 EO units | C35r ethers (CHARMM's PEG model, fitted to PEG conformations and hydration) |
| ester groups and fatty chains | CHARMM36 lipids (charges of its triglyceride/phospholipid esters and of oleate/linoleate) |
| water | CHARMM TIP3P |

Each arm joins the two sets at one C–C bond. The 30 bonded terms at those joins and at the glycerol middle
carbon exist in neither set; they are copied from the closest existing term and listed in
`molecule/charmm/analogies.txt`. Everything else comes unchanged from the GROMACS port of CHARMM36
(`charmm36-feb2026_cgenff-5.0.ff`, MacKerell lab), which `parameterize_charmm.py` downloads into `forcefield/`.

Simulation settings are the CHARMM ones from the GROMACS manual: 1.2 nm cutoffs, van der Waals force
switched off between 1.0 and 1.2 nm, no dispersion correction, bonds to hydrogen constrained.

## Layout

| Path | Contents |
|---|---|
| `environment.yml` | conda environment `sbo-md` (setup and analysis; not used for running GROMACS) |
| `scripts/build_molecule.py` | SMILES to 3D conformers (`molecule/sbo10_confs.sdf`) |
| `scripts/parameterize_charmm.py` | CHARMM topology (`molecule/charmm`); downloads the force field into `forcefield/` |
| `scripts/build_system.py` | packs one simulation box and writes its GROMACS coordinates and topology |
| `scripts/setup_survey.py` | builds all survey run directories under `$RCAC_SCRATCH/sbo_md/charmm` |
| `mdp/` | GROMACS settings templates, with every setting explained in comments |
| `scripts/run_md.sh` | Slurm job: runs all stages of one run directory; can be resubmitted to continue |
| `scripts/submit_survey.sh` | submits the survey jobs |
| `scripts/benchmark.sh` | measures simulation speed for a given number of cores |
| `scripts/analyze_survey.py` | density, drift and speed of every survey run (`results/`) |

Simulation output lives in scratch, not in this repository. Scratch is purged, but everything there
can be rebuilt from these scripts.

## Running the survey

```bash
# 1. Build (conda environment active). Skip the first two if molecule/ already has the files.
python scripts/build_molecule.py
python scripts/parameterize_charmm.py
python scripts/setup_survey.py

# 2. Submit (no conda environment active)
bash scripts/submit_survey.sh neat40     # or: mix, or nothing for all runs

# 3. Check on jobs
squeue -u $USER
tail $RCAC_SCRATCH/sbo_md/charmm/*/slurm-*.out

# 4. Summarize (conda environment active)
python scripts/analyze_survey.py
```

Each run goes through these stages: `em` (energy minimization), `nvt` (fixed volume, reach the
temperature), `compress` (neat systems only: hot and pressurized, to close packing gaps),
`equil` (constant pressure, density settles), `prod` (the part that is analyzed).
