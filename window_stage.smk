import glob
import subprocess
from pathlib import Path

configfile: "config.yaml"

RESIDUE = config["target_aa"]

PDB_IDS = [
    Path(f).name.replace(".ss.out", "")
    for f in glob.glob("stride_work/annotations/*.ss.out")
]

rule all:
    input:
        expand("windows/window_for_{aa}_in_{pdb}.tsv", pdb=PDB_IDS, aa=[RESIDUE])

rule extract_windows:
    input:
        annotation = "stride_work/annotations/{pdb}.ss.out"
    output:
        window_tsv = "windows/window_for_{aa}_in_{pdb}.tsv"
    params:
        aa = "{aa}"
    run:
        subprocess.run(
            [
                "python", "scripts/extract_windows.py",
                input.annotation,
                output.window_tsv,
                params.aa
            ],
            check=True
        )
