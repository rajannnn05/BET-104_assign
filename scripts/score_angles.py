import os
import sys
import gzip
import argparse
import numpy as np
import pandas as pd
from dataclasses import dataclass
from typing import List, Optional, Dict
from Bio.PDB import PDBParser
from tqdm import tqdm

BULK_MAP: Dict[str, str] = {
    "K": "Large",        "R": "Bulky",        "D": "Intermediate", "E": "Large",
    "G": "Tiny",         "A": "Tiny",         "V": "Small",        "L": "Intermediate",
    "I": "Intermediate", "M": "Large",        "P": "Small",        "S": "Small",
    "T": "Small",        "N": "Intermediate", "Q": "Large",        "C": "Small",
    "F": "Bulky",        "Y": "Bulky",        "W": "Bulky",        "H": "Large"
}


@dataclass
class TripletAngle:
    pdb_id:            str
    neighbor_aa:       str
    bulk_class:        str
    orientation_angle: float


def signed_angle(v1: np.ndarray, v2: np.ndarray, ref: np.ndarray) -> float:
    v1  = v1  / np.linalg.norm(v1)
    v2  = v2  / np.linalg.norm(v2)
    ref = ref / np.linalg.norm(ref)
    return np.degrees(np.arctan2(np.dot(np.cross(v1, v2), ref), np.dot(v1, v2)))


def open_structure(pdb_id: str, pdbs_dir: str):
    fpath = os.path.join(pdbs_dir, f"{pdb_id}.pdb.gz")
    if not os.path.exists(fpath):
        return None
    parser = PDBParser(QUIET=True)
    with gzip.open(fpath, "rt") as fh:
        return parser.get_structure(pdb_id, fh)


def lookup_residue(structure, chain_id: str, resnum: int):
    try:
        for model in structure:
            for res in model[chain_id]:
                if res.id[1] == resnum:
                    return res
    except (KeyError, Exception):
        return None
    return None


def alpha_carbon(res) -> Optional[np.ndarray]:
    return res["CA"].get_coord() if res and "CA" in res else None


def sc_centroid(res) -> Optional[np.ndarray]:
    backbone = {"N", "CA", "C", "O"}
    coords = [a.get_coord() for a in res if a.get_name() not in backbone]
    return np.mean(coords, axis=0) if coords else None


def process_triplets(
    df: pd.DataFrame,
    structure,
    pdb_id: str,
    target_aa: str
) -> List[TripletAngle]:
    results: List[TripletAngle] = []
    for i in range(0, len(df), 3):
        try:
            pr, cr, nr = df.iloc[i], df.iloc[i + 1], df.iloc[i + 2]
        except IndexError:
            continue
        if cr[0] != target_aa or cr[11] != "HHH":
            continue
        chain = cr[1]
        r_prev = lookup_residue(structure, chain, int(pr[2]))
        r_cent = lookup_residue(structure, chain, int(cr[2]))
        r_next = lookup_residue(structure, chain, int(nr[2]))
        if not r_prev or not r_cent or not r_next:
            continue
        ca_p, ca_c = alpha_carbon(r_prev), alpha_carbon(r_cent)
        sc_p, sc_c = sc_centroid(r_prev),  sc_centroid(r_cent)
        if any(x is None for x in [ca_p, ca_c, sc_p, sc_c]):
            continue
        axis = ca_c - ca_p
        if np.linalg.norm(axis) == 0:
            continue
        try:
            ang = signed_angle(sc_p - ca_p, sc_c - ca_c, axis)
        except Exception:
            continue
        neighbor = pr[9]
        bulk = BULK_MAP.get(neighbor)
        if bulk:
            results.append(TripletAngle(pdb_id, neighbor, bulk, ang))
    return results


def main() -> None:
    ap = argparse.ArgumentParser(description="Score sidechain orientation angles for helix tripeptide windows")
    ap.add_argument("windows_dir",  help="Directory containing window .tsv files")
    ap.add_argument("output_file",  help="Destination path for angles.tsv")
    ap.add_argument("target_aa",    help="Three-letter target residue code")
    ap.add_argument("pdbs_dir",     nargs="?", default="pdb_inputs",
                    help="Directory containing .pdb.gz structures")
    args = ap.parse_args()

    tsv_files = sorted(f for f in os.listdir(args.windows_dir) if f.endswith(".tsv"))
    all_records: List[TripletAngle] = []
    structure_cache: Dict[str, object] = {}

    for fname in tqdm(tsv_files, desc="Scoring orientation angles"):
        fpath = os.path.join(args.windows_dir, fname)
        if os.path.getsize(fpath) == 0:
            continue
        try:
            df = pd.read_csv(fpath, sep="\t", header=None)
        except Exception:
            continue
        if df.empty:
            continue
        pdb_id = df.iloc[0, 12]
        if pdb_id not in structure_cache:
            structure_cache[pdb_id] = open_structure(pdb_id, args.pdbs_dir)
        structure = structure_cache[pdb_id]
        if structure is None:
            continue
        all_records.extend(process_triplets(df, structure, pdb_id, args.target_aa))

    os.makedirs(os.path.dirname(args.output_file), exist_ok=True)
    pd.DataFrame([
        {
            "pdb":        r.pdb_id,
            "left_aa":    r.neighbor_aa,
            "size_class": r.bulk_class,
            "angle":      r.orientation_angle
        }
        for r in all_records
    ]).to_csv(args.output_file, sep="\t", index=False)

    print(f"Saved {len(all_records)} records to {args.output_file}")


if __name__ == "__main__":
    main()
