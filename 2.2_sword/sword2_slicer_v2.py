#!/usr/bin/env python3
"""
sword2_slicer_v0.py

For each ID folder inside output_sword2/ (e.g. lpg0035_A):
  1. read SWORD2_summary.txt
  2. take the "Optimal partition" block (domains + PU ranges)
  3. find <ID>.pdb in the source PDB directory
  4. write the sliced PDB(s) into target_sliced_SWORD2/

Output names:
  every domain -> <ID>_dom1_<start>-<end>.pdb, <ID>_dom2_<start>-<end>_<start>-<end>.pdb, ...
              (chain suffix such as _A is dropped from <ID>; one start-end block per
               PU range, so discontinuous domains get several; unsliced proteins
               are written as <ID>_dom1_1-<N>.pdb)

Usage:
  python slice_sword2.py -s /path/to/all_pdbs -i output_sword2 -o target_sliced_SWORD2
"""
import argparse
import re
import sys
from pathlib import Path


def parse_optimal_partition(summary_file):
    """Return {domain_number: [(start, end), ...]} for the Optimal partition."""
    domains = {}
    in_optimal = False
    current = None

    with open(summary_file) as fh:
        for raw in fh:
            line = raw.strip()

            if line.startswith("Optimal partition"):
                in_optimal = True
                continue
            if not in_optimal:
                continue
            # a "-----" line after we started, once domains were read, ends the block
            if line.startswith("-----"):
                if domains:
                    break
                continue
            if line.startswith("Alternative partition"):
                break

            m = re.match(r"Domain:\s*(\d+)", line)
            if m:
                current = int(m.group(1))
                domains.setdefault(current, [])
                continue

            m = re.match(r"PU:\s*(\d+)\s*-\s*(\d+)", line)
            if m and current is not None:
                domains[current].append((int(m.group(1)), int(m.group(2))))

    return domains


def find_pdb(source_dir, id_name):
    # SWORD2 folders carry a chain suffix (e.g. lpg0035_A); source PDBs don't
    base = re.sub(r"_[A-Za-z0-9]$", "", id_name)
    for name in (id_name, base):
        exact = source_dir / f"{name}.pdb"
        if exact.exists():
            return exact
    for name in (id_name, base):
        hits = sorted(source_dir.glob(f"{name}*.pdb"))
        if hits:
            return hits[0]
    return None


def slice_pdb(pdb_path, ranges, by_index):
    """Keep ATOM/HETATM/ANISOU lines whose residue falls in any range."""
    out = []
    order = {}  # residue key -> sequential index (1-based), used with --by-index

    with open(pdb_path) as fh:
        for line in fh:
            rec = line[:6].strip()
            if rec not in ("ATOM", "HETATM", "ANISOU"):
                continue
            # chain (col 22), resSeq (23-26), iCode (27)
            key = (line[21], line[22:26].strip(), line[26])
            if key not in order:
                order[key] = len(order) + 1

            num = order[key] if by_index else int(key[1])
            if any(a <= num <= b for a, b in ranges):
                out.append(line if line.endswith("\n") else line + "\n")

    out.append("END\n")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-s", "--source", required=True, help="dir with all original PDBs")
    ap.add_argument("-i", "--input", default="output_sword2", help="SWORD2 output dir")
    ap.add_argument("-o", "--output", default="target_sliced_SWORD2")
    ap.add_argument("--by-index", action="store_true",
                    help="treat PU ranges as 1..N positions instead of PDB residue numbers")
    ap.add_argument("--always-suffix", action="store_true",
                    help="use _dom1 suffix even when there is only one domain")
    args = ap.parse_args()

    source_dir = Path(args.source)
    input_dir = Path(args.input)
    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)

    done, missing = 0, []

    for id_dir in sorted(p for p in input_dir.iterdir() if p.is_dir()):
        id_name = id_dir.name
        summary = id_dir / "SWORD2_summary.txt"

        if not summary.exists():
            missing.append(f"{id_name}: no SWORD2_summary.txt")
            continue

        domains = parse_optimal_partition(summary)
        if not domains:
            missing.append(f"{id_name}: no Optimal partition found")
            continue

        pdb = find_pdb(source_dir, id_name)
        if pdb is None:
            missing.append(f"{id_name}: PDB not found in source dir")
            continue

        for dom, ranges in domains.items():
            lines = slice_pdb(pdb, ranges, args.by_index)
            range_tag = "_".join(f"{a}-{b}" for a, b in ranges)
            base_name = re.sub(r"_[A-Za-z0-9]$", "", id_name)  # drop chain suffix (_A)
            name = f"{base_name}_dom{dom}_{range_tag}.pdb"
            (out_dir / name).write_text("".join(lines))
            print(f"{id_name}: domain {dom} {ranges} -> {name}")
        done += 1

    print(f"\nFinished: {done} IDs sliced into {out_dir}/")
    if missing:
        print(f"Skipped {len(missing)}:")
        for m in missing:
            print("  -", m)


if __name__ == "__main__":
    sys.exit(main())
