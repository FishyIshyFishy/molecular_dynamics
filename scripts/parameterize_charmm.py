"""Build a CHARMM topology for the model SBO-10 molecule, for GROMACS.

The molecule is assembled from two CHARMM parameter sets, the way CHARMM-GUI builds PEG-containing lipids:

  glycerol + EO units      C35r ether force field (CHARMM's PEG model; fitted to PEG conformations and
                           hydration). Types CC32A / CC31A (carbons), OC30A (ether O), HCA2A / HCA1A (H).
  ester + fatty chains     CHARMM36 lipid force field, with the ester charges of its triglyceride and
                           phospholipid esters and the chain charges of its oleate and linoleate.
                           Types CTL2 (ester CH2 and chain CH2), OSL, CL, OBL, CEL1, CTL3 and their H.
  water                    CHARMM TIP3P (TIP3P with small van der Waals sites on the hydrogens).

The two sets have the same Lennard-Jones parameters for these carbons and oxygens, so they mix without
any change to the non-bonded interactions. Each arm joins the sets at one C-C bond (last EO carbon to the
ester CH2). The bonded parameters that cross that junction, and those around the glycerol middle carbon
(C35r has no branched carbon bonded to an ether oxygen), are not in either set. They are copied from the
closest existing term ("by analogy", which is also how the CGenFF program fills gaps). Every one of them is
listed in molecule/charmm/analogies.txt.

Every other parameter is taken unchanged from the GROMACS port of CHARMM36 (charmm36-feb2026_cgenff-5.0.ff,
by Wacha and Lemkul, from the MacKerell lab site). The script downloads it into forcefield/ if missing.

Writes molecule/charmm/sbo_water.top and .gro (one SBO-10 plus one water; build_system.py scales that up),
molecule/charmm/analogies.txt, and the link molecule/charmm/charmm36.ff.
"""
import itertools
import re
import tarfile
import urllib.request
from collections import defaultdict
from pathlib import Path

import networkx as nx
import numpy as np
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "molecule" / "charmm"
FF_NAME = "charmm36-feb2026_cgenff-5.0.ff"
FF_DIR = ROOT / "forcefield" / FF_NAME
FF_URL = f"https://mackerell.umaryland.edu/download.php?filename=CHARMM_ff_params_files/{FF_NAME}.tgz"


# ---------------------------------------------------------------------------------------------------------
# Atom types and charges
# ---------------------------------------------------------------------------------------------------------
# Heavy atom: (type, charge, hydrogen type, hydrogen charge). Sources:
#   ether O, carbons bonded to it      C35r PEGM residue (top_all35_ethers.rtf): O -0.34, CH2 C -0.01, H 0.09.
#                                      The glycerol CH gets C +0.08, H 0.09 so it also carries +0.17 per
#                                      carbon, which keeps each ether neutral, as in PEG.
#   ester CH2-O-C(=O)-CH2              CHARMM36 lipid esters (TAG and POPC residues): CH2 C +0.08, O -0.49,
#                                      C +0.90, =O -0.63, alpha CH2 C -0.22; H 0.09
#   chains                             CHARMM36 oleate / linoleate (OLE, LIN): CH2 -0.18, =CH- -0.15 (H 0.15),
#                                      CH3 -0.27; H 0.09
ROLES = {
    "ether_O":     ("OC30A", -0.34, None, None),
    "ether_CH2":   ("CC32A", -0.01, "HCA2A", 0.09),
    "glycerol_CH": ("CC31A", 0.08, "HCA1A", 0.09),
    "ester_O":     ("OSL", -0.49, None, None),
    "carbonyl_O":  ("OBL", -0.63, None, None),
    "carbonyl_C":  ("CL", 0.90, None, None),
    "ester_CH2":   ("CTL2", 0.08, "HAL2", 0.09),
    "alpha_CH2":   ("CTL2", -0.22, "HAL2", 0.09),
    "alkene_CH":   ("CEL1", -0.15, "HEL1", 0.15),
    "chain_CH2":   ("CTL2", -0.18, "HAL2", 0.09),
    "chain_CH3":   ("CTL3", -0.27, "HAL3", 0.09),
}


def heavy_role(atom: Chem.Atom) -> str:
    sym, nbrs = atom.GetSymbol(), list(atom.GetNeighbors())
    if sym == "O":
        if atom.GetDegree() == 1:
            return "carbonyl_O"
        carbonyl = any(is_carbonyl_c(n) for n in nbrs)
        return "ester_O" if carbonyl else "ether_O"
    assert sym == "C", sym
    if is_carbonyl_c(atom):
        return "carbonyl_C"
    if atom.GetHybridization() == Chem.HybridizationType.SP2:
        return "alkene_CH"
    n_h = atom.GetTotalNumHs(includeNeighbors=True)
    if any(n.GetSymbol() == "O" and heavy_role(n) == "ester_O" for n in nbrs):
        return "ester_CH2"
    if any(n.GetSymbol() == "O" for n in nbrs):
        return "ether_CH2" if n_h == 2 else "glycerol_CH"
    if any(is_carbonyl_c(n) for n in nbrs):
        return "alpha_CH2"
    return "chain_CH3" if n_h == 3 else "chain_CH2"


def is_carbonyl_c(atom: Chem.Atom) -> bool:
    return atom.GetSymbol() == "C" and any(
        b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(atom).GetSymbol() == "O" for b in atom.GetBonds())


def assign(mol: Chem.Mol):
    """Type, charge and name of every atom, in the atom order of the SDF file."""
    types, charges, names = [None] * mol.GetNumAtoms(), [0.0] * mol.GetNumAtoms(), [None] * mol.GetNumAtoms()
    counts = defaultdict(int)
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "H":
            continue
        t, q, ht, hq = ROLES[heavy_role(atom)]
        types[atom.GetIdx()], charges[atom.GetIdx()] = t, q
        for n in atom.GetNeighbors():
            if n.GetSymbol() == "H":
                types[n.GetIdx()], charges[n.GetIdx()] = ht, hq
    for atom in mol.GetAtoms():
        counts[atom.GetSymbol()] += 1
        names[atom.GetIdx()] = f"{atom.GetSymbol()}{counts[atom.GetSymbol()]}"
    assert None not in types
    return types, charges, names


# ---------------------------------------------------------------------------------------------------------
# Reading the force field's parameter tables
# ---------------------------------------------------------------------------------------------------------
class Params:
    """Bonded parameter tables of the GROMACS CHARMM port, with GROMACS's lookup rules."""

    def __init__(self, ff: Path):
        self.bonds, self.angles = {}, {}
        self.propers, self.impropers = defaultdict(list), defaultdict(list)
        self.atomtypes = {}
        section = None
        for line in (ff / "ffnonbonded.itp").read_text().splitlines():
            line = line.split(";")[0].strip()
            if m := re.match(r"\[\s*(\w+)\s*\]", line):
                section = m.group(1)
            elif line and not line.startswith("#") and section == "atomtypes":
                f = line.split()
                self.atomtypes.setdefault(f[0], float(f[2]))  # mass; first entry is the standard one
        for line in (ff / "ffbonded.itp").read_text().splitlines():
            line = line.split(";")[0].strip()
            if m := re.match(r"\[\s*(\w+)\s*\]", line):
                section = m.group(1)
                continue
            if not line or line.startswith("#"):
                continue
            f = line.split()
            if section == "bondtypes":
                self.bonds[tuple(f[:2])] = f[3:5]
            elif section == "angletypes":
                self.angles[tuple(f[:3])] = f[4:8]
            elif section == "dihedraltypes" and f[4] == "9":
                self.propers[tuple(f[:4])].append(f[5:8])
            elif section == "dihedraltypes" and f[4] == "2":
                self.impropers[tuple(f[:4])].append(f[5:7])

    def bond(self, t):
        return self.bonds.get(tuple(t)) or self.bonds.get(tuple(t[::-1]))

    def angle(self, t):
        return self.angles.get(tuple(t)) or self.angles.get(tuple(t[::-1]))

    @staticmethod
    def _wild(table, t):
        """Best match allowing X wildcards, in either direction; fewest wildcards wins (as in GROMACS)."""
        best, best_n = None, -1
        for key, terms in table.items():
            for cand in (tuple(t), tuple(t[::-1])):
                if all(k == "X" or k == c for k, c in zip(key, cand)):
                    n = sum(k != "X" for k in key)
                    if n > best_n:
                        best, best_n = terms, n
        return best

    def proper(self, t):
        return self._wild(self.propers, t)

    def improper(self, t):
        return self._wild(self.impropers, t)


# ---------------------------------------------------------------------------------------------------------
# Analogies for parameters that neither set has
# ---------------------------------------------------------------------------------------------------------
TO_ETHER = {"CTL2": "CC32A", "HAL2": "HCA2A", "OSL": "OC30A"}  # lipid type -> closest C35r type
TO_LIPID = {"CC32A": "CTL2", "HCA2A": "HAL2"}                    # C35r type -> closest lipid type
CH_TO_CH2 = {"CC31A": "CC32A", "HCA1A": "HCA2A"}                 # branched carbon -> unbranched, within C35r
ETHER_TYPES = {"CC32A", "CC31A", "OC30A", "HCA2A", "HCA1A"}


def analog_candidates(t):
    """Substitutions to try, in order, for a term that is missing.

    The term is moved entirely into the parameter set its central atom(s) belong to. A dihedral around the
    junction bond itself (C35r carbon - lipid CH2) counts as C35r, because that bond is the C-C bond of the
    last EO unit. Terms around the glycerol CH use the unbranched C35r carbon.
    """
    mid = t[1:-1] if len(t) > 2 else t
    ether_home = any(x in ETHER_TYPES for x in mid)
    first = TO_ETHER if ether_home else TO_LIPID
    second = TO_LIPID if ether_home else TO_ETHER
    sub = lambda t, *maps: tuple(next((m[x] for m in maps if x in m), x) for x in t)  # noqa: E731
    return [sub(t, first), sub(t, first, CH_TO_CH2), sub(t, CH_TO_CH2), sub(t, second), sub(t, second, CH_TO_CH2)]


def resolve(kind, t, params: Params, analogies: dict):
    """None if GROMACS will find the parameters itself, else the explicit parameters to write."""
    look = {"bond": params.bond, "angle": params.angle, "proper": params.proper}[kind]
    if look(t):
        return None
    for cand in analog_candidates(t):
        if found := look(cand):
            analogies[(kind, tuple(t))] = (cand, found)
            return found
    raise RuntimeError(f"no parameters and no analogy for {kind} {' '.join(t)}")


# ---------------------------------------------------------------------------------------------------------
# Topology
# ---------------------------------------------------------------------------------------------------------
def get_forcefield() -> None:
    if (FF_DIR / "forcefield.itp").exists():
        return
    FF_DIR.parent.mkdir(exist_ok=True)
    tgz = FF_DIR.parent / f"{FF_NAME}.tgz"
    print(f"downloading {FF_URL}")
    urllib.request.urlretrieve(FF_URL, tgz)
    with tarfile.open(tgz) as tar:
        tar.extractall(FF_DIR.parent, filter="data")
    tgz.unlink()


def build(mol: Chem.Mol, params: Params):
    types, charges, names = assign(mol)
    assert abs(sum(charges)) < 1e-9, f"net charge {sum(charges)}"
    g = nx.Graph([(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()])
    bonds = sorted(tuple(sorted(e)) for e in g.edges)
    angles = sorted({(a, j, c) if a < c else (c, j, a)
                     for j in g for a, c in itertools.combinations(sorted(g[j]), 2)})
    propers = sorted({(i, j, k, l) if i < l else (l, k, j, i)
                      for j, k in g.edges for i in g[j] if i != k for l in g[k] if l not in (j, i)})
    pairs = sorted({tuple(sorted((d[0], d[3]))) for d in propers})
    # Ester impropers keep the carbonyl planar; atom order as in the CHARMM lipid topology (C O_ester C_alpha =O)
    impropers = []
    for a in mol.GetAtoms():
        if is_carbonyl_c(a):
            nb = {heavy_role(n): n.GetIdx() for n in a.GetNeighbors()}
            impropers.append((a.GetIdx(), nb["ester_O"], nb["alpha_CH2"], nb["carbonyl_O"]))

    analogies = {}
    tt = lambda idx: [types[i] for i in idx]  # noqa: E731
    lines = ["[ moleculetype ]", "; name  nrexcl", "SBO     3", "", "[ atoms ]",
             ";   nr  type    resnr res  atom  cgnr   charge     mass"]
    for i, (t, q, n) in enumerate(zip(types, charges, names), start=1):
        lines.append(f"{i:6d}  {t:<6s}  1  SBO  {n:<5s} {i:5d}  {q:7.3f}  {params.atomtypes[t]:8.4f}")

    def section(title, terms, kind, funct):
        lines.extend(["", f"[ {title} ]"])
        for idx in terms:
            ids = " ".join(f"{i + 1:5d}" for i in idx)
            if kind is None:
                lines.append(f"{ids}  {funct}")
                continue
            p = resolve(kind, tt(idx), params, analogies)
            if p is None:
                lines.append(f"{ids}  {funct}")
            elif kind == "proper":  # one line per cosine term
                lines.extend(f"{ids}  {funct}  {' '.join(term)}  ; analogy" for term in p)
            else:
                lines.append(f"{ids}  {funct}  {' '.join(p)}  ; analogy")

    section("bonds", bonds, "bond", 1)
    section("pairs", pairs, None, 1)
    section("angles", angles, "angle", 5)
    section("dihedrals", propers, "proper", 9)
    for idx in impropers:
        assert params.improper(tt(idx)), tt(idx)
    section("dihedrals", impropers, None, 2)
    return types, charges, names, "\n".join(lines) + "\n", analogies, len(bonds), len(angles), len(propers)


def main() -> None:
    get_forcefield()
    params = Params(FF_DIR)
    mol = Chem.SDMolSupplier(str(ROOT / "molecule" / "sbo10_confs.sdf"), removeHs=False)[0]
    types, charges, names, itp, analogies, nb, na, nd = build(mol, params)

    OUT.mkdir(parents=True, exist_ok=True)
    link = OUT / "charmm36.ff"
    if not link.exists():
        link.symlink_to(Path("..") / ".." / "forcefield" / FF_NAME)
    top = (f"; One SBO-10 and one water, CHARMM36 lipid + C35r ether + CHARMM TIP3P.\n"
           f"; Written by scripts/parameterize_charmm.py; see that file for where every parameter comes from.\n\n"
           f'#include "charmm36.ff/forcefield.itp"\n\n{itp}\n'
           f'#include "charmm36.ff/tip3p.itp"\n\n'
           f"[ system ]\nSBO-10 + water, CHARMM\n\n[ molecules ]\nSBO        1\nSOL        1\n")
    (OUT / "sbo_water.top").write_text(top)

    xyz = mol.GetConformer().GetPositions() / 10
    xyz -= xyz.min(0) - 0.5
    edge = xyz.max() + 1.5
    water = np.array([[0.0, 0.0, 0.0], [0.0957, 0.0, 0.0], [-0.0240, 0.0927, 0.0]]) + edge - 0.5
    rows = [("SBO", n, p) for n, p in zip(names, xyz)] + [("SOL", n, p) for n, p in zip(("OW", "HW1", "HW2"), water)]
    gro = ["SBO-10 + water, CHARMM", str(len(rows))]
    for i, (res, n, (x, y, z)) in enumerate(rows, start=1):
        gro.append(f"{1 if res == 'SBO' else 2:5d}{res:<5s}{n:>5s}{i:5d}{x:8.3f}{y:8.3f}{z:8.3f}")
    gro.append(f"{edge:10.5f}{edge:10.5f}{edge:10.5f}")
    (OUT / "sbo_water.gro").write_text("\n".join(gro) + "\n")

    notes = ["Bonded parameters not present in CHARMM36 / C35r, copied from the closest existing term.",
             "Format: kind  atom types in SBO-10  <-  atom types whose parameters were used  :  parameters",
             "(bond: b0 nm, kb kJ/mol/nm2; angle: theta deg, k kJ/mol/rad2, r_UB nm, k_UB; "
             "dihedral: phase deg, k kJ/mol, multiplicity per cosine term)", ""]
    for (kind, t), (cand, p) in sorted(analogies.items()):
        vals = " | ".join(" ".join(x) for x in p) if kind == "proper" else " ".join(p)
        notes.append(f"{kind:<7s} {'-'.join(t):<30s} <-  {'-'.join(cand):<30s} :  {vals}")
    (OUT / "analogies.txt").write_text("\n".join(notes) + "\n")

    counts = defaultdict(int)
    for t in types:
        counts[t] += 1
    print(f"{len(types)} atoms, net charge {sum(charges):+.4f} e, mass {sum(params.atomtypes[t] for t in types):.2f}")
    print("atom types:", ", ".join(f"{t} {n}" for t, n in sorted(counts.items())))
    print(f"{nb} bonds, {na} angles, {nd} dihedrals; {len(analogies)} terms by analogy "
          f"(listed in {(OUT / 'analogies.txt').relative_to(ROOT)})")


if __name__ == "__main__":
    main()
