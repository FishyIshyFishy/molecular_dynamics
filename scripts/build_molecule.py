"""Build the model SBO-10 molecule (EO inserted at the ester bonds) and save 3D conformers.

Model: glycerol whose three oxygens each carry an EO chain that ends in a fatty acid ester,
  glycerol-O-(CH2CH2O)n-C(=O)-R
with n = 3, 4, 3 (10 EO total) and R = linoleic (sn-1, sn-3) and oleic (sn-2), all double bonds cis.

Outputs (in molecule/):
  sbo10.smi          the SMILES
  sbo10_confs.sdf    several 3D conformers with hydrogens; atom order is the reference for everything else
"""
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

OUT = Path(__file__).resolve().parents[1] / "molecule"
N_CONFS = 8
KOH = 56.106  # g/mol

LINOLEOYL = r"C(=O)CCCCCCC/C=C\C/C=C\CCCCC"
OLEOYL = r"C(=O)CCCCCCC/C=C\CCCCCCCC"


def arm(n_eo: int, acyl: str) -> str:
    """Glycerol oxygen, n_eo ethylene oxide units, then the acyl group."""
    return "O" + "CCO" * n_eo + acyl


SMILES = f"C({arm(3, LINOLEOYL)})C({arm(4, OLEOYL)})C{arm(3, LINOLEOYL)}"


def main() -> None:
    OUT.mkdir(exist_ok=True)
    mol = Chem.MolFromSmiles(SMILES)
    mw = Descriptors.MolWt(mol)
    n_ester = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OX2][#6]")))
    n_oh = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OX2H]")))
    n_eo = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OX2][CH2][CH2][OX2]")))
    print("SMILES:", Chem.MolToSmiles(mol))
    print(f"formula {CalcMolFormula(mol)}, {mw:.1f} g/mol, {Chem.AddHs(mol).GetNumAtoms()} atoms")
    print(f"esters {n_ester}, OH groups {n_oh}, EO units {n_eo}")
    print(f"saponification number {n_ester * KOH * 1000 / mw:.0f} mg KOH/g (data sheet: approx. 125)")
    print(f"hydroxyl value {n_oh * KOH * 1000 / mw:.0f} mg KOH/g (data sheet: approx. 42)")

    molh = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 2026
    params.useRandomCoords = True  # needed for a molecule this large and flexible
    cids = list(AllChem.EmbedMultipleConfs(molh, numConfs=N_CONFS, params=params))
    if not cids:
        raise RuntimeError("RDKit could not generate any 3D conformer")
    AllChem.MMFFOptimizeMoleculeConfs(molh, maxIters=2000)
    molh.SetProp("_Name", "SBO")
    with Chem.SDWriter(str(OUT / "sbo10_confs.sdf")) as w:
        for cid in cids:
            xyz = molh.GetConformer(cid).GetPositions()
            extent = np.ptp(xyz, axis=0).max() / 10
            rg = np.sqrt(((xyz - xyz.mean(0)) ** 2).sum(1).mean()) / 10
            print(f"conformer {cid}: longest box edge {extent:.2f} nm, radius of gyration {rg:.2f} nm")
            w.write(molh, confId=cid)
    (OUT / "sbo10.smi").write_text(Chem.MolToSmiles(mol) + "\n")


if __name__ == "__main__":
    main()
