"""Pack a simulation box of SBO-10 (and optionally water) and write GROMACS inputs for it.

Example:
  python scripts/build_system.py --n-sbo 10 --wt-frac 0.33 --out $RCAC_SCRATCH/sbo_md/charmm/mix10_298K

Writes <out>/conf.gro (starting coordinates) and <out>/topol.top (topology), and copies the CHARMM
force field folder (charmm36.ff), which topol.top includes, into <out>.

Packmol places the SBO-10 molecules; water is then filled into the remaining space on a grid.
The box starts below the real density because rigid copies of a big molecule cannot be placed
without gaps. The constant-pressure stages of the simulation then shrink the box to its natural density.
"""
import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from rdkit import Chem
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

ROOT = Path(__file__).resolve().parents[1]
MOLDIR = ROOT / "molecule"
TEMPLATE = MOLDIR / "charmm"  # one SBO-10 + one water, from parameterize_charmm.py
PACKMOL = Path(sys.executable).parent / "packmol"
M_SBO, M_WATER = 1321.95, 18.015  # g/mol
NM3_PER_CM3_MOL = 602.214  # (g/mol) / (g/cm^3) / 602.214 = volume in nm^3
MARGIN = 1.0  # angstrom kept free at each box face so molecules do not clash across the periodic boundary

WATER_GEOM = np.array([[0.0, 0.0, 0.0], [0.0957, 0.0, 0.0], [-0.0240, 0.0927, 0.0]])  # nm; O, H, H of TIP3P
WATER_CLEARANCE = 0.26  # nm, minimum distance between a water oxygen and any SBO-10 atom


def read_template():
    """Residue and atom names for one SBO and one water, as the topology expects them."""
    lines = (TEMPLATE / "sbo_water.gro").read_text().splitlines()[2:-1]
    names = [(line[5:10].strip(), line[10:15].strip()) for line in lines]
    return names[:-3], names[-3:]


def write_top(n_sbo: int, n_water: int, title: str, out: Path) -> None:
    text = (TEMPLATE / "sbo_water.top").read_text()
    head, _, tail = text.partition("[ system ]")
    mol_names = [l.split()[0] for l in tail.split("[ molecules ]")[1].splitlines()
                 if l.strip() and not l.strip().startswith(";")]
    counts = [(mol_names[0], n_sbo)] + ([(mol_names[1], n_water)] if n_water else [])
    body = "".join(f"{name:<10s}{n}\n" for name, n in counts)
    out.write_text(f"{head}[ system ]\n{title}\n\n[ molecules ]\n{body}")


def pack_sbo(n_sbo: int, edge_nm: float, seed: int) -> np.ndarray:
    """Place the SBO-10 molecules with Packmol. Returns coordinates in nm."""
    confs = Chem.SDMolSupplier(str(MOLDIR / "sbo10_confs.sdf"), removeHs=False)
    per_conf = [len(part) for part in np.array_split(np.arange(n_sbo), len(confs))]
    hi = edge_nm * 10 - MARGIN
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        inp = [f"tolerance 2.0\nfiletype pdb\noutput packed.pdb\nseed {seed}\n"]
        for i, (mol, n) in enumerate(zip(confs, per_conf)):
            if n == 0:
                continue
            Chem.MolToPDBFile(mol, str(tmp / f"sbo{i}.pdb"))
            inp.append(f"structure sbo{i}.pdb\n  number {n}\n"
                       f"  inside box {MARGIN} {MARGIN} {MARGIN} {hi:.2f} {hi:.2f} {hi:.2f}\nend structure\n")
        (tmp / "pack.inp").write_text("\n".join(inp))
        with open(tmp / "pack.inp") as f:  # Packmol rereads its input, so it needs a real file, not a pipe
            res = subprocess.run([str(PACKMOL)], stdin=f, cwd=tmp, capture_output=True, text=True)
        if "Success!" not in res.stdout:
            raise RuntimeError("Packmol did not find a packing. Try a lower --pack-density.\n" + res.stdout[-3000:])
        xyz = [[float(l[30:38]), float(l[38:46]), float(l[46:54])]
               for l in (tmp / "packed.pdb").read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
    return np.array(xyz) / 10


def fill_water(sbo_xyz: np.ndarray, edge: float, n_water: int, seed: int) -> np.ndarray:
    """Put n_water waters on a regular grid in the space not occupied by SBO-10.

    Packmol is slow at placing thousands of waters around big molecules, and a grid is enough:
    energy minimization and the first picoseconds of dynamics erase the regular arrangement.
    """
    rng = np.random.default_rng(seed)
    tree = cKDTree(np.mod(sbo_xyz, edge), boxsize=edge)  # boxsize makes distances respect the periodic box
    spacing = 0.31  # nm; a cubic grid with this spacing has the density of liquid water
    while True:
        n = int(edge // spacing)
        grid = (np.indices((n, n, n)).reshape(3, -1).T + 0.5) * (edge / n)
        free = grid[tree.query(grid)[0] > WATER_CLEARANCE]
        if len(free) >= n_water:
            break
        spacing *= 0.98
        if spacing < 0.27:
            raise RuntimeError("Not enough room for the water. Try a lower --pack-density.")
    oxygens = free[np.sort(rng.choice(len(free), n_water, replace=False))]
    rot = Rotation.random(n_water, random_state=seed).as_matrix()  # one random orientation per water
    return (oxygens[:, None, :] + np.einsum("nij,aj->nai", rot, WATER_GEOM)).reshape(-1, 3)


def write_gro(path: Path, title: str, names_sbo, names_water, n_sbo: int, n_water: int, xyz: np.ndarray, edge: float) -> None:
    lines = [title, str(len(xyz))]
    i = 0
    for res, names in enumerate([names_sbo] * n_sbo + [names_water] * n_water, start=1):
        for resname, atomname in names:
            x, y, z = xyz[i]
            i += 1
            lines.append(f"{res % 100000:5d}{resname:<5s}{atomname:>5s}{i % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}")
    lines.append(f"{edge:10.5f}{edge:10.5f}{edge:10.5f}")
    path.write_text("\n".join(lines) + "\n")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--n-sbo", type=int, required=True)
    p.add_argument("--wt-frac", type=float, default=1.0, help="weight fraction of SBO-10; 1.0 means no water")
    p.add_argument("--pack-density", type=float, help="starting density in g/cm^3 (default 0.30 neat, 0.85 with water)")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()

    n_water = round(a.n_sbo * M_SBO * (1 - a.wt_frac) / a.wt_frac / M_WATER)
    mass = a.n_sbo * M_SBO + n_water * M_WATER
    density = a.pack_density or (0.85 if n_water else 0.30)
    edge = (mass / density / NM3_PER_CM3_MOL) ** (1 / 3)
    names_sbo, names_water = read_template()

    a.out.mkdir(parents=True, exist_ok=True)
    title = f"{a.n_sbo} SBO-10 + {n_water} water, CHARMM"
    xyz = pack_sbo(a.n_sbo, edge, a.seed)
    if n_water:
        xyz = np.vstack([xyz, fill_water(xyz, edge, n_water, a.seed)])
    assert len(xyz) == a.n_sbo * len(names_sbo) + n_water * 3
    write_gro(a.out / "conf.gro", title, names_sbo, names_water, a.n_sbo, n_water, xyz, edge)
    write_top(a.n_sbo, n_water, title, a.out / "topol.top")
    # A copy, not a link, so later changes to the force field folder do not alter this run
    shutil.copytree((TEMPLATE / "charmm36.ff").resolve(), a.out / "charmm36.ff", dirs_exist_ok=True)
    actual_wt = a.n_sbo * M_SBO / mass
    print(f"{a.out.name}: {title}; {len(xyz)} atoms; {actual_wt:.1%} SBO-10 by weight; "
          f"box edge {edge:.2f} nm at {density:.2f} g/cm^3")


if __name__ == "__main__":
    main()
