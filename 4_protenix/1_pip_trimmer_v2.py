import argparse
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors


def trim_pip_to_headgroup(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")

    ring6 = Chem.MolFromSmarts("[C;R1]1[C;R1][C;R1][C;R1][C;R1][C;R1]1")
    matches = mol.GetSubstructMatches(Chem.MolFromSmarts("[P](=[O])-[O;X2]-[CH2;X4]"))
    if not matches:
        raise ValueError("Could not find phosphate-to-glycerol linkage.")

    _, _, o_bridge_idx, ch2_idx = matches[0]
    rw = Chem.RWMol(mol)
    rw.RemoveBond(o_bridge_idx, ch2_idx)
    frags = Chem.GetMolFrags(rw.GetMol(), asMols=True, sanitizeFrags=True)

    ring_frags = [f for f in frags if f.HasSubstructMatch(ring6)]
    if len(ring_frags) != 1:
        raise ValueError(f"Expected 1 inositol-containing fragment, found {len(ring_frags)}.")

    head = ring_frags[0]
    Chem.SanitizeMol(head)
    unassigned = sum(1 for _, tag in Chem.FindMolChiralCenters(head, includeUnassigned=True) if tag == "?")
    return Chem.MolToSmiles(head), rdMolDescriptors.CalcMolFormula(head), unassigned


def parse_args():
    parser = argparse.ArgumentParser(
        description="Trim fatty acid tails and glycerol linker from PIP SMILES in a TSV to keep the inositol head group.",
        epilog="Examples:\n  python3 pip_trimmer_v1.py --smiles ligands_smiles.tsv\n  python3 pip_trimmer_v1.py -s ligands_smiles.tsv",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-s",
        "--smiles",
        required=True,
        help="Path to input TSV file containing 'name' and 'smiles' columns.",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    df = pd.read_csv(args.smiles, sep="\t")
    out_rows = []
    for _, row in df.iterrows():
        out_smi, formula, unassigned = trim_pip_to_headgroup(row["smiles"])
        print(f"{row['name']:10s} | formula={formula:12s} | unassigned_chiral={unassigned} | {out_smi}")
        out_rows.append({
            "name": row["name"],
            "smiles": out_smi,
            "formula": formula,
            "unassigned_chiral": unassigned,
        })

    pd.DataFrame(out_rows)[["name", "smiles", "formula", "unassigned_chiral"]].to_csv(
        "trimmed_headgroups_out.tsv", sep="\t", index=False
    )


if __name__ == "__main__":
    main()
