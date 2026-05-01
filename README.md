# Helix Neighbor Steric Analysis

Asks whether the steric bulk of the residue at position i−1 predicts how an Arginine at position i rotates its sidechain inside an alpha-helix. Processes protein structures at scale and summarises the result as a density curve per bulk class.

---

## Motivation

Alpha-helical residues pack tightly. A bulkier neighbor at i−1 should, in principle, reduce the rotational freedom of the ARG sidechain at position i by occupying part of its rotamer well. This analysis tests that prediction geometrically across ~50,000 PDB entries.

---

## How It Works

1. **STRIDE annotation** — each `.pdb.gz` is decompressed and fed to STRIDE; the ASG output lines record secondary structure per residue
2. **Window extraction** — a sliding window across each STRIDE file finds every tripeptide where the center is the target residue; context is written as a 14-column TSV
3. **Angle scoring** — for each `HHH` window (all three residues in helix), BioPython loads the coordinates and computes the signed dihedral between the two CA→sidechain-centroid vectors, projected onto the helix axis
4. **Visualization** — density curves are drawn per bulk class and saved as a PNG

---

## Directory Layout

```
.
├── launch_pipeline.sh        entry point
├── config.yaml               target residue setting
├── stride_stage.smk          Stage 1 — decompress + annotate
├── window_stage.smk          Stage 2 — sliding window extraction
├── angle_stage.smk           Stage 3 — orientation angle scoring
├── scripts/
│   ├── extract_windows.py    dataclass-based STRIDE parser + window builder
│   ├── score_angles.py       dataclass-based angle scorer with structure cache
│   └── draw_curves.R         pink-magenta density curves
├── pdb_inputs/               compressed input structures
├── stride_work/
│   ├── flat/                 temp decompressed PDBs
│   └── annotations/          STRIDE .ss.out files
├── windows/                  per-PDB context TSVs
└── analysis/                 angles.tsv, angle_plot.png
```

---

## Usage

```bash
chmod +x launch_pipeline.sh
./launch_pipeline.sh [PDB_INPUTS] [STRIDE_EXEC]
```

Defaults: `pdb_inputs/` and `/usr/local/bin/stride`. To regenerate the plot without rerunning the pipeline:

```bash
Rscript scripts/draw_curves.R
```

Individual stages can be run directly:

```bash
export PDB_INPUTS=pdb_inputs STRIDE_EXEC=/usr/local/bin/stride
snakemake -s stride_stage.smk --cores 8
snakemake -s window_stage.smk --cores 8
snakemake -s angle_stage.smk  --cores 8
```

---

## Implementation Notes

`extract_windows.py` and `score_angles.py` both use `@dataclass` records (`ResidueRecord`, `TripletAngle`) and `argparse` for argument handling. `score_angles.py` caches loaded PDB structures in a dictionary keyed by PDB ID so each structure file is opened only once across multiple window files. The R script uses base-R `transform()` instead of `dplyr::mutate()` and `setNames()` to build the color vector.

---

## Size Classification

| Class | Residues |
|-------|----------|
| Tiny | G, A |
| Small | V, P, S, T, C |
| Intermediate | L, I, N, D |
| Large | K, M, Q, H, E |
| Bulky | R, F, Y, W |

---

## Outputs

| File | Description |
|------|-------------|
| `analysis/angles.tsv` | `pdb`, `left_aa`, `size_class`, `angle` — one row per qualifying tripeptide |
| `analysis/angle_plot.png` | Density curves, light pink (Tiny) to deep magenta (Bulky) |

---

## Dependencies

- Python 3.10+: `biopython`, `numpy`, `pandas`, `tqdm` — `pip install -r requirements.txt`
- R: `ggplot2`, `readr`
- STRIDE binary on PATH or passed as the second argument
- Snakemake >= 7.0
