#!/usr/bin/env python3
import argparse
import csv
import json
import re
from pathlib import Path


def read_fasta(path):
    name, seq = None, []
    for line in path.read_text().splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = re.sub(r"[^\w.-]", "_", line[1:].split()[0]), []
        elif line:
            seq.append(line.upper())
    if name:
        yield name, "".join(seq)


def read_ligands_tsv(path):
    pips = {}
    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        for row_idx, row in enumerate(reader):
            if not row or not row[0].strip() or row[0].lstrip().startswith("#"):
                continue
            if len(row) < 2:
                continue
            name_raw = row[0].strip()
            smiles = row[1].strip()
            if row_idx == 0 and name_raw.lower() in {"name", "ligand", "id"} and smiles.lower() in {"smiles", "smi", "ligand"}:
                continue
            name = re.sub(r"[^\w.-]", "_", name_raw)
            if name and smiles:
                pips[name] = smiles
    return pips


def main():
    parser = argparse.ArgumentParser(
        description="Generate Protenix batch input JSON from FASTA sequences, a ligand SMILES TSV file, and local .a3m MSA files.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Examples:
  python make_json_input.py -f fastas -l ligands_smiles.tsv -m msa_files
  python make_json_input.py --fasta-dir ./fastas --ligands ./ligands_smiles.tsv --msa-dir ./msa_files -o batch.json

Expected input formats:
  1. FASTA directory (--fasta-dir): .fa, .fasta, or .faa files with standard amino acid sequences.
  2. Ligands TSV (--ligands): Tab-separated file with columns 'name<TAB>smiles' (optional header row).
  3. MSA directory (--msa-dir): Optional directory containing <domain_name>.a3m files matching FASTA headers.
""",
    )
    parser.add_argument(
        "-f",
        "--fasta-dir",
        default="fastas",
        help="Directory containing domain FASTA files (.fa, .fasta, .faa) (default: fastas)",
    )
    parser.add_argument(
        "-l",
        "--ligands",
        required=True,
        help="Path to tab-separated (.tsv) file containing ligand names and SMILES strings",
    )
    parser.add_argument(
        "-m",
        "--msa-dir",
        default=None,
        help="Directory containing local <domain>.a3m MSA files (optional)",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="batch.json",
        help="Output JSON file path (default: batch.json)",
    )
    args = parser.parse_args()

    fasta_dir = Path(args.fasta_dir)
    ligands_path = Path(args.ligands)
    msa_dir = Path(args.msa_dir).expanduser().resolve() if args.msa_dir else None
    out_path = Path(args.output)

    if not fasta_dir.is_dir():
        raise FileNotFoundError(f"FASTA directory not found: {fasta_dir}")
    if not ligands_path.is_file():
        raise FileNotFoundError(f"Ligands TSV file not found: {ligands_path}")
    if msa_dir is not None and not msa_dir.is_dir():
        raise FileNotFoundError(f"MSA directory not found: {msa_dir}")

    pips = read_ligands_tsv(ligands_path)
    if not pips:
        raise ValueError(f"No valid ligand entries found in {ligands_path}")

    domains = {}
    for f in sorted(fasta_dir.glob("*")):
        if f.suffix.lower() in {".fa", ".fasta", ".faa"}:
            for name, seq in read_fasta(f):
                if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", seq):
                    print(f"WARNING: {name} has non-standard characters, skipping")
                    continue
                domains[name] = seq

    msa_paths = {}
    if msa_dir is not None:
        for d in domains:
            candidate = msa_dir / f"{d}.a3m"
            if candidate.is_file():
                msa_paths[d] = str(candidate)
            else:
                print(f"WARNING: no .a3m file found for {d} in {msa_dir}")

    jobs = []
    for d, seq in domains.items():
        protein_chain = {"sequence": seq, "count": 1}
        if d in msa_paths:
            protein_chain["unpairedMsaPath"] = msa_paths[d]
        for p, smi in pips.items():
            jobs.append(
                {
                    "name": f"{d}__{p}",
                    "sequences": [
                        {"proteinChain": dict(protein_chain)},
                        {"ligand": {"ligand": smi, "count": 1}},
                    ],
                }
            )

    with out_path.open("w", encoding="utf-8") as f_out:
        json.dump(jobs, f_out, indent=2)

    print(len(domains), "domains x", len(pips), "ligands =", len(jobs), "jobs")


if __name__ == "__main__":
    main()
