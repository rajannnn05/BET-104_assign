configfile: "config.yaml"

import glob
import os
import subprocess
from pathlib import Path

RESIDUE    = config["target_aa"]
PDB_INPUTS = os.environ.get("PDB_INPUTS", "pdb_inputs")

PDB_IDS = [
    Path(f).name.replace(".ss.out", "")
    for f in glob.glob("stride_work/annotations/*.ss.out")
]

rule all:
    input:
        "analysis/angles.tsv"

rule score_angles:
    input:
        expand("windows/window_for_{aa}_in_{pdb}.tsv", pdb=PDB_IDS, aa=[RESIDUE])
    output:
        "analysis/angles.tsv"
    params:
        aa   = RESIDUE,
        pdbs = PDB_INPUTS
    run:
        subprocess.run(
            [
                "python", "scripts/score_angles.py",
                "windows",
                str(output[0]),
                params.aa,
                params.pdbs
            ],
            check=True
        )
