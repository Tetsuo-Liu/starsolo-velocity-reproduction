# STARsolo velocity reproduction

Minimal reproduction of a strand-orientation diagnostic and RNA-velocity input generation from Cell Ranger BAMs.

The diagnostic compares CpG24h Cell Ranger Gene Expression counts with an existing velocyto loom and STARsolo `Forward`/`Reverse` quantification. The regeneration workflow uses all Gene Expression barcodes in the filtered Cell Ranger matrices for seven samples; it does not perform biological filtering, normalization, smoothing, or velocity modeling.

## Published outputs

The already generated seven-sample outputs are available in this [restricted Google Drive folder](https://drive.google.com/drive/folders/1_CDAUnrD-NJQnQOz7TAl5LMZGbgO9fEQ):

| File | SHA-256 |
| --- | --- |
| `cellranger_filtered_velocity.h5ad` | `b5dcdab5f7284bfa21365ddc1c3f30a8824e745a2ed202c50570eba7ec710f91` |
| `cellranger_filtered_velocity.loom` | `ad0428d0a87bf052fbf9de5a4019b0b2d5324de32c3e1e80b6a7239f5431957c` |

The files contain 12,905 cells and 32,285 Gene Expression features. Their main matrix is `spliced + unspliced + ambiguous`; the three raw integer matrices are also stored as layers. `reference_outputs/` contains the corresponding QC tables and run summary.

## Setup

Linux, [uv](https://docs.astral.sh/uv/), and sufficient storage are required. 28 CPU cores and about 80 GB RAM are recommended; smaller systems can be used with reduced parallelism.

```bash
git clone https://github.com/Tetsuo-Liu/starsolo-velocity-reproduction.git
cd starsolo-velocity-reproduction
uv sync --frozen
```

Input files are held in a restricted Rutgers Globus collection. Repository access does not grant data access. Before downloading, obtain permission for collection `c1392f66-a88d-41f1-9d81-14a666cee63d`, run Globus Connect Personal on the compute host, and authenticate the CLI:

```bash
uv run globus login
```

Clone this repository below your home directory. The workflow detects the local Globus Connect Personal collection and transfers files into the ignored `data/` directory with checksum verification.

## Reproduce the CpG24h diagnosis

```bash
uv run snakemake \
  diagnose_legacy_loom \
  --cores 28 \
  --resources mem_mb=80000
```

This obtains the CpG24h Cell Ranger BAM, BAM index, filtered feature matrix, and legacy loom; downloads STAR 2.7.11b and `refdata-gex-mm10-2020-A`; builds one STAR index; runs STARsolo with `Forward` and `Reverse`; and regenerates the three PNGs below.

![Total counts](figures/cpg24h_total_counts.png)

![Cell totals](figures/cpg24h_cell_total_scatter.png)

![Gene totals](figures/cpg24h_gene_total_scatter.png)

Cell Ranger RNA is used as a comparison reference, not as ground truth. The diagnostic changes only `--soloStrand` between the two STARsolo runs.

## Regenerate the seven-sample outputs

To download all seven samples and the legacy CpG24h loom separately:

```bash
uv run snakemake download_inputs --cores 8
```

To quantify all seven samples with `--soloStrand Reverse` and build H5AD, loom, and QC files:

```bash
uv run snakemake \
  regenerate_velocity \
  --cores 28 \
  --resources mem_mb=80000
```

Each sample requests 14 threads and 40 GB RAM, so the command runs at most two samples concurrently. Outputs are written below `results/final/` and are ignored by Git.

STARsolo is called with `--soloFeatures Gene Velocyto` because STAR 2.7.11b requires Gene quantification when generating Velocyto matrices. The intermediate Gene matrix is then removed; retained sample outputs contain only `spliced`, `unspliced`, and `ambiguous` matrices plus logs and run information. The H5AD and loom use identical cell and gene order, and the workflow reads both files back to verify their matrices.

Run Snakemake without a target to display the available public targets. The pinned STAR and 10x reference URLs, checksums, sample order, and STARsolo resources are in `config.yaml`.

## License

MIT
