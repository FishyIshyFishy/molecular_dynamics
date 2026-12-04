"""Create the run directories for the survey simulations.

The survey is a set of short, small simulations meant to answer, before any production run:
  1. Does CHARMM reproduce the measured density of neat SBO-10
     (0.98 g/cm^3 at 23 C, 0.96 at 50 C)?
  2. Does the 33 wt% mixture give the same picture in a 10-molecule and a 40-molecule box?
  3. How long do density and structure take to settle, and how fast do the simulations run?

Usage (with the sbo-md conda environment active):
  python scripts/setup_survey.py            # builds every run under $RCAC_SCRATCH/sbo_md/charmm
  python scripts/setup_survey.py --quick    # same systems with very short stages, for testing the pipeline

Each run directory gets conf.gro, topol.top, one .mdp settings file per stage, and stages.txt (the stage order).
"""
import argparse
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MDP = ROOT / "mdp"

# name: (number of SBO-10, weight fraction of SBO-10, temperature in K)
RUNS = {
    "neat40_296K": (40, 1.0, 296.15),   # 23 C, data sheet density 0.98
    "neat40_323K": (40, 1.0, 323.15),   # 50 C, data sheet density 0.96
    "mix10_298K": (10, 0.33, 298.15),
    "mix40_298K": (40, 0.33, 298.15),
}


def stages(neat: bool, temperature: float, quick: bool):
    """(name, description, settings) for each MD stage, in order. Times in ps."""
    ps = (lambda full, short: short if quick else full)
    out = [("nvt", "Fixed volume. Random starting velocities; the thermostat brings the system to temperature.",
            dict(dt=0.001, time=ps(100, 5), temperature=temperature, pcoupl="no", pressure=1.0, gen_vel="yes"))]
    if neat:
        out.append(("compress", "Hot and pressurized, to close the gaps left by packing and to let the chains rearrange quickly.",
                    dict(dt=0.002, time=ps(1000, 1000), temperature=450.0, pcoupl="C-rescale", pressure=100.0, gen_vel="no")))
    out.append(("equil", "Constant pressure at the target temperature, so the density settles. Not used for analysis.",
                dict(dt=0.002, time=ps(2000, 20), temperature=temperature, pcoupl="C-rescale", pressure=1.0, gen_vel="no")))
    out.append(("prod", "Constant pressure at the target temperature. This is the stage that gets analyzed.",
                dict(dt=0.002, time=ps(20000, 20), temperature=temperature, pcoupl="C-rescale", pressure=1.0, gen_vel="no")))
    return out


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", type=Path, default=Path(os.environ.get("RCAC_SCRATCH", ".")) / "sbo_md" / "charmm")
    p.add_argument("--quick", action="store_true", help="very short stages, for testing")
    p.add_argument("--only", nargs="*", help="build only these runs")
    a = p.parse_args()

    for seed, (name, (n_sbo, wt, temperature)) in enumerate(RUNS.items(), start=1):
        if a.only and name not in a.only:
            continue
        run = a.root / name
        if (run / "conf.gro").exists():
            print(f"{name}: already built, skipping")
            continue
        subprocess.run([sys.executable, str(ROOT / "scripts" / "build_system.py"), "--n-sbo", str(n_sbo),
                        "--wt-frac", str(wt), "--seed", str(seed), "--out", str(run)], check=True)
        (run / "em.mdp").write_text((MDP / "em.mdp").read_text())
        names = ["em"]
        for stage, description, s in stages(wt == 1.0, temperature, a.quick):
            nsteps = round(s["time"] / s["dt"])
            text = (MDP / "md.mdp").read_text().format(
                description=description, dt=s["dt"], nsteps=nsteps, nstxtc=min(5000, nsteps),
                continuation="no" if s["gen_vel"] == "yes" else "yes",
                temperature=s["temperature"], pcoupl=s["pcoupl"], pressure=s["pressure"],
                gen_vel=s["gen_vel"], seed=seed)
            (run / f"{stage}.mdp").write_text(text)
            names.append(stage)
        (run / "stages.txt").write_text("\n".join(names) + "\n")


if __name__ == "__main__":
    main()
