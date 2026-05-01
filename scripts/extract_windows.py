import re
import os
import sys
import argparse
import pandas as pd
from dataclasses import dataclass
from typing import List, Optional
from pathlib import Path

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"
}


@dataclass
class ResidueRecord:
    res3:    str
    chain:   str
    resnum:  int
    idx:     int
    ss_code: str
    ss_name: str
    phi:     float
    psi:     float
    area:    float


def parse_stride_file(path: str) -> List[ResidueRecord]:
    records: List[ResidueRecord] = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ASG"):
                continue
            parts = line.split()
            if len(parts) < 10:
                continue
            m = re.match(r"\d+", parts[3])
            if not m:
                continue
            try:
                records.append(ResidueRecord(
                    res3    = parts[1],
                    chain   = parts[2],
                    resnum  = int(m.group()),
                    idx     = int(parts[4]),
                    ss_code = parts[5],
                    ss_name = parts[6],
                    phi     = float(parts[7]),
                    psi     = float(parts[8]),
                    area    = float(parts[9])
                ))
            except (ValueError, IndexError):
                continue
    return records


def build_window_rows(records: List[ResidueRecord], target: str, pdb_id: str) -> list:
    rows = []
    for i in range(1, len(records) - 1):
        center = records[i]
        if center.res3 != target:
            continue
        prev, nxt = records[i - 1], records[i + 1]
        triplet_seq = "".join(THREE_TO_ONE.get(r.res3, "X") for r in (prev, center, nxt))
        ss_triplet  = prev.ss_code + center.ss_code + nxt.ss_code
        pos_str = (
            f"{center.chain}:{prev.resnum},"
            f"{center.chain}:{center.resnum},"
            f"{center.chain}:{nxt.resnum}"
        )
        for r in (prev, center, nxt):
            rows.append([
                r.res3, r.chain, r.resnum, r.idx,
                r.ss_code, r.ss_name, r.phi, r.psi, r.area,
                THREE_TO_ONE.get(r.res3, "X"),
                triplet_seq, ss_triplet, pdb_id, pos_str
            ])
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description="Extract tripeptide windows from a STRIDE annotation file")
    ap.add_argument("stride_file",  help="Path to .ss.out from STRIDE")
    ap.add_argument("output_tsv",   help="Destination .tsv for window rows")
    ap.add_argument("target_aa",    help="Three-letter residue code to centre windows on")
    args = ap.parse_args()

    pdb_id  = Path(args.stride_file).name.split(".")[0]
    records = parse_stride_file(args.stride_file)
    rows    = build_window_rows(records, args.target_aa, pdb_id)

    os.makedirs(os.path.dirname(args.output_tsv), exist_ok=True)
    pd.DataFrame(rows).to_csv(args.output_tsv, sep="\t", index=False, header=False)


if __name__ == "__main__":
    main()
