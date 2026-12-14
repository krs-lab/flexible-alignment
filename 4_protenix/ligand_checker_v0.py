import argparse
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Draw, rdMolDescriptors


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compare old and new ligand SMILES TSVs, report chemical/chiral changes, and save a side-by-side 2D comparison image.",
        epilog=(
            "Examples:\n"
            "  python3 ligand_checker_v0.py --old-lig old_smiles.tsv --new-lig new_smiles.tsv\n"
            "  python3 ligand_checker_v0.py -o ligands_smiles.tsv -n trimmed_headgroups_out.tsv"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-o",
        "--old-lig",
        required=True,
        help="Path to old ligand TSV file containing 'name' and 'smiles' columns.",
    )
    parser.add_argument(
        "-n",
        "--new-lig",
        required=True,
        help="Path to new (trimmed) ligand TSV file containing 'name' and 'smiles' columns.",
    )
    parser.add_argument(
        "--out-img",
        default="ligand_comparison.png",
        help="Output path for the side-by-side 2D comparison PNG (default: ligand_comparison.png).",
    )
    return parser.parse_args()


def summarize_mol(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    formula = rdMolDescriptors.CalcMolFormula(mol)
    heavy = mol.GetNumHeavyAtoms()
    unassigned = sum(1 for _, tag in Chem.FindMolChiralCenters(mol, includeUnassigned=True) if tag == "?")
    return mol, formula, heavy, unassigned


def main():
    args = parse_args()
    old_df = pd.read_csv(args.old_lig, sep="\t")
    new_df = pd.read_csv(args.new_lig, sep="\t")

    merged = pd.merge(old_df, new_df, on="name", suffixes=("_old", "_new"))
    mols = []
    legends = []

    for _, row in merged.iterrows():
        name = row["name"]
        m_old, f_old, h_old, u_old = summarize_mol(row["smiles_old"])
        m_new, f_new, h_new, u_new = summarize_mol(row["smiles_new"])

        print(
            f"{name:10s} | "
            f"old={f_old:12s} ({h_old:2d} heavy, unass={u_old}) -> "
            f"new={f_new:12s} ({h_new:2d} heavy, unass={u_new}) | "
            f"delta_heavy={h_new - h_old:+d}"
        )

        AllChem.Compute2DCoords(m_old)
        AllChem.Compute2DCoords(m_new)
        mols.extend([m_old, m_new])
        legends.extend([
            f"{name} OLD ({f_old}, {h_old}h, unass={u_old})",
            f"{name} NEW ({f_new}, {h_new}h, unass={u_new})",
        ])

    if mols:
        img = Draw.MolsToGridImage(mols, molsPerRow=2, subImgSize=(440, 330), legends=legends)
        img.save(args.out_img)
        print(f"Saved comparison image to {args.out_img}")


if __name__ == "__main__":
    main()