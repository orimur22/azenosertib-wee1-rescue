"""Align Azenosertib rescue leads to crystal AZD1775 (8X7) in WEE1 (PDB: 5V5Y)."""

import csv
import io
import math
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign, rdShapeHelpers

ROOT = Path(__file__).resolve().parent.parent
PDB_PATH = ROOT / "02_failure_diagnosis" / "structures" / "pdb_00005v5y.pdb"
OUT_CSV = ROOT / "04_validation_and_showcase" / "3d_wee1_interactions.csv"
OUT_SDF = ROOT / "04_validation_and_showcase" / "5v5y_aligned_leads.sdf"

LEADS = [
    ("Parent_Azenosertib", "C=CCn1c(=O)c2cnc(Nc3ccc(N4CCN(C)CC4)cc3)nc2n1-c1ccc2c(n1)[C@@](O)(CC)CC2"),
    ("AZ-06_Me_PipC", "Cn1c(=O)c2cnc(Nc3ccc(C4CCN(C)CC4)cc3)nc2n1-c1ccc2c(n1)[C@@](O)(CC)CC2"),
    ("AZ-03_Me_AzaPip", "Cn1c(=O)c2cnc(Nc3ccc(N4CCN(C)CC4)nc3)nc2n1-c1ccc2c(n1)[C@@](O)(CC)CC2"),
    ("AZ-08_Et_MorphAza", "CCn1c(=O)c2cnc(Nc3ccc(N4CCOCC4)nc3)nc2n1-c1ccc2c(n1)[C@@](O)(CC)CC2"),
    ("AZ-01_Et_PipC", "CCn1c(=O)c2cnc(Nc3ccc(C4CCN(C)CC4)cc3)nc2n1-c1ccc2c(n1)[C@@](O)(CC)CC2"),
]


def load_8x7_and_pocket(pdb_path: Path):
    lig_lines = []
    prot_atoms = []
    key_atoms = {"CYS379": [], "ASN376": [], "LYS328": []}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("HETATM") and line[17:20].strip() == "8X7":
            lig_lines.append(line)
        elif line.startswith("ATOM") and line[21] == "A":
            resnum = int(line[22:26])
            atomname = line[12:16].strip()
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            if not atomname.startswith("H"):
                prot_atoms.append(xyz)
            if resnum == 379 and atomname in ("N", "O"):
                key_atoms["CYS379"].append(xyz)
            elif resnum == 376 and atomname in ("ND2", "OD1"):
                key_atoms["ASN376"].append(xyz)
            elif resnum == 328 and atomname == "NZ":
                key_atoms["LYS328"].append(xyz)
    lig_mol = Chem.MolFromPDBBlock("\n".join(lig_lines) + "\nEND\n", removeHs=True)
    return lig_mol, prot_atoms, key_atoms


def min_dist(pts_a, pts_b):
    best = 999.0
    for ax, ay, az in pts_a:
        for bx, by, bz in pts_b:
            d2 = (ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2
            if d2 < best * best:
                best = math.sqrt(d2)
    return best


def main():
    ref_mol, prot_atoms, key_atoms = load_8x7_and_pocket(PDB_PATH)
    sio = io.StringIO()
    writer = Chem.SDWriter(sio)
    rows = []

    for name, smi in LEADS:
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        cids = AllChem.EmbedMultipleConfs(mol, numConfs=25, randomSeed=42)
        AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=300)

        best_score = -1e9
        best_cid = 0
        best_metrics = None

        for cid in cids:
            o3a = rdMolAlign.GetCrippenO3A(mol, ref_mol, prbCid=cid, refCid=0)
            o3a.Align()
            shape_sim = 1.0 - rdShapeHelpers.ShapeTanimotoDist(mol, ref_mol, confId1=cid, confId2=0)

            conf = mol.GetConformer(cid)
            heavy_xyz, polar_xyz = [], []
            for idx, atom in enumerate(mol.GetAtoms()):
                if atom.GetAtomicNum() == 1:
                    continue
                pos = conf.GetAtomPosition(idx)
                xyz = (pos.x, pos.y, pos.z)
                heavy_xyz.append(xyz)
                if atom.GetAtomicNum() in (7, 8):
                    polar_xyz.append(xyz)

            d_clash = min_dist(heavy_xyz, prot_atoms)
            d_cys = min_dist(polar_xyz, key_atoms["CYS379"])
            d_asn = min_dist(polar_xyz, key_atoms["ASN376"])
            d_lys = min_dist(polar_xyz, key_atoms["LYS328"])

            clash_pen = max(0.0, 2.0 - d_clash) * 5.0
            score = shape_sim - 0.1 * max(0.0, d_cys - 3.5) - clash_pen
            if score > best_score:
                best_score = score
                best_cid = cid
                best_metrics = (shape_sim, d_clash, d_cys, d_asn, d_lys)

        mol_no_h = Chem.RemoveHs(mol)
        mol_no_h.SetProp("_Name", name)
        mol_no_h.SetProp("AZD1775_Shape_Sim", f"{best_metrics[0]:.3f}")
        writer.write(mol_no_h, confId=best_cid)

        rows.append({
            "ID": name,
            "AZD1775_3D_Shape_Sim": round(best_metrics[0], 3),
            "Min_Protein_Dist_A": round(best_metrics[1], 2),
            "Hinge_Dist_CYS379_A": round(best_metrics[2], 2),
            "Gatekeeper_Dist_ASN376_A": round(best_metrics[3], 2),
            "CatLys_Dist_LYS328_A": round(best_metrics[4], 2),
            "Steric_Clash_Free": best_metrics[1] >= 1.9,
        })

    writer.close()
    OUT_SDF.write_text(sio.getvalue(), encoding="utf-8")
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print("Saved 3D WEE1 interaction results to:", OUT_CSV)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
