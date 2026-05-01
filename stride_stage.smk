import os
import glob
import subprocess
from pathlib import Path

STRIDE_EXEC = os.environ.get("STRIDE_EXEC", "stride")
PDB_INPUTS  = os.environ.get("PDB_INPUTS", "pdb_inputs")

PDB_IDS = [
    Path(f).name.replace(".pdb.gz", "")
    for f in glob.glob(f"{PDB_INPUTS}/*.pdb.gz")
]

rule all:
    input:
        expand("stride_work/annotations/{pdb}.ss.out", pdb=PDB_IDS)

rule decompress:
    input:
        gz = f"{PDB_INPUTS}/{{pdb}}.pdb.gz"
    output:
        flat = temp("stride_work/flat/{pdb}.pdb")
    shell:
        "zcat {input.gz} > {output.flat}"

rule annotate:
    input:
        flat = "stride_work/flat/{pdb}.pdb"
    output:
        annotation = "stride_work/annotations/{pdb}.ss.out"
    run:
        out = subprocess.run(
            [STRIDE_EXEC, input.flat],
            capture_output=True,
            text=True
        )
        Path(output.annotation).parent.mkdir(parents=True, exist_ok=True)
        Path(output.annotation).write_text(out.stdout)
