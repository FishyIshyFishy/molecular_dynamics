"""Summarize the survey runs: density, how much it is still drifting, and simulation speed.

Usage (with the sbo-md conda environment active):
  python scripts/analyze_survey.py
Writes results/survey_summary.csv and results/survey_density.png.

For each run, the first quarter of the production stage is discarded and the rest is split in two halves.
If the two halves give different mean densities, the system had not settled and the run needs to be longer.
"""
import argparse
import os
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyedr

ROOT = Path(__file__).resolve().parents[1]
MEASURED = {296: 0.98, 323: 0.96}  # g/cm^3, neat SBO-10, from the data sheet (23 C and 50 C)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", type=Path, default=Path(os.environ.get("RCAC_SCRATCH", ".")) / "sbo_md" / "charmm")
    a = p.parse_args()

    rows = []
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharex=True)
    for run in sorted(d for d in a.root.iterdir() if (d / "prod.edr").exists()):
        e = pyedr.edr_to_dict(str(run / "prod.edr"))
        t, rho = e["Time"] / 1000, e["Density"] / 1000  # ns, g/cm^3
        keep = t >= t[0] + 0.25 * (t[-1] - t[0])
        first, second = np.array_split(rho[keep], 2)
        temperature = int(re.search(r"_(\d+)K", run.name).group(1))
        neat = run.name.startswith("neat")
        log = (run / "prod.log").read_text()
        speed = re.search(r"^Performance:\s+([\d.]+)", log, re.M)
        rows.append({
            "run": run.name,
            "finished": (run / "prod.gro").exists(),
            "length_ns": round(t[-1] - t[0], 2),
            "density_g_cm3": round(rho[keep].mean(), 4),
            "second_half_minus_first": round(second.mean() - first.mean(), 4),
            "measured": MEASURED.get(temperature) if neat else None,
            "error_percent": round(100 * (rho[keep].mean() / MEASURED[temperature] - 1), 1) if neat else None,
            "temperature_K": round(e["Temperature"][keep].mean(), 1),
            "ns_per_day": float(speed.group(1)) if speed else None,
        })
        ax = axes[0] if neat else axes[1]
        block = max(1, len(t) // 200)  # average in blocks so the curve is readable
        n = len(t) // block * block
        ax.plot(t[:n].reshape(-1, block).mean(1), rho[:n].reshape(-1, block).mean(1), label=run.name)
    for temperature, value in MEASURED.items():
        axes[0].axhline(value, color="gray", ls="--", lw=0.8)
        axes[0].annotate(f"measured, {temperature - 273} °C", (0, value), fontsize=7, va="bottom", color="gray")
    for ax, title in zip(axes, ("Neat SBO-10", "33 wt% SBO-10 in water")):
        ax.set(title=title, xlabel="time in production stage (ns)", ylabel="density (g/cm³)")
        ax.legend(fontsize=7)
    fig.tight_layout()

    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    fig.savefig(out / "survey_density.png", dpi=150)
    table = pd.DataFrame(rows)
    table.to_csv(out / "survey_summary.csv", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
