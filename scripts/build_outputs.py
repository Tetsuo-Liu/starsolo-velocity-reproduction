#!/usr/bin/env python3
"""Combine seven Reverse STARsolo runs into matched H5AD and loom files."""

from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
import yaml

from velocity_io import (
    align_velocity,
    annotation_from_gtf,
    axis_sum,
    read_cellranger,
    read_starsolo,
    spearman,
    unique_symbols,
    validate_pair,
    write_loom,
)


ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    with args.config.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    samples = list(cfg["samples"])
    cellranger_matrices = []
    layers = {name: [] for name in ("spliced", "unspliced", "ambiguous")}
    input_checksums = {}
    cell_ids: list[str] = []
    sample_column: list[str] = []
    barcode_column: list[str] = []
    sample_rows = []
    gene_ids = gene_symbols = None

    for sample in samples:
        count = ROOT / cfg["globus"]["data_root"] / "cellranger" / sample / "count"
        reference = read_cellranger(count / "sample_filtered_feature_bc_matrix.h5")
        if len(reference.barcodes) != cfg["samples"][sample]:
            raise ValueError(f"{sample}: unexpected number of filtered barcodes")
        if len(reference.gene_ids) != cfg["expected_genes"]:
            raise ValueError(f"{sample}: unexpected number of Gene Expression features")
        if gene_ids is None:
            gene_ids, gene_symbols = reference.gene_ids, reference.gene_symbols
        elif not reference.gene_ids.equals(gene_ids) or not reference.gene_symbols.equals(gene_symbols):
            raise ValueError(f"{sample}: Cell Ranger gene order differs")
        velocity = align_velocity(
            read_starsolo(ROOT / cfg["outputs"]["work_root"] / "Reverse" / sample),
            reference,
            sample,
        )
        with (
            ROOT / cfg["outputs"]["work_root"] / "Reverse" / sample / "run_info.yaml"
        ).open(encoding="utf-8") as handle:
            input_checksums[sample] = yaml.safe_load(handle)["input_checksums"]
        cellranger_matrices.append(reference.matrix)
        for name in layers:
            layers[name].append(getattr(velocity, name))
        cell_ids.extend(f"{sample}:{barcode}" for barcode in reference.barcodes)
        sample_column.extend([sample] * len(reference.barcodes))
        barcode_column.extend(reference.barcodes.astype(str))
        velocity_total = velocity.total
        sample_rows.append(
            {
                "scope": sample,
                "n_cells": len(reference.barcodes),
                "n_genes": len(reference.gene_ids),
                "cellranger_rna_total": int(reference.matrix.sum()),
                "spliced_total": int(velocity.spliced.sum()),
                "unspliced_total": int(velocity.unspliced.sum()),
                "ambiguous_total": int(velocity.ambiguous.sum()),
                "velocity_total": int(velocity_total.sum()),
                "velocity_to_cellranger_ratio": float(velocity_total.sum() / reference.matrix.sum()),
                "cell_total_spearman": spearman(axis_sum(reference.matrix, 1), axis_sum(velocity_total, 1)),
                "gene_total_spearman": spearman(axis_sum(reference.matrix, 0), axis_sum(velocity_total, 0)),
            }
        )

    def stack(items):
        return sparse.vstack(items, format="csr", dtype=np.int32)

    cellranger = stack(cellranger_matrices)
    velocity_layers = {name: stack(items) for name, items in layers.items()}
    velocity_total = sum(velocity_layers.values()).tocsr().astype(np.int32)
    if cellranger.shape != (sum(cfg["samples"].values()), cfg["expected_genes"]):
        raise ValueError(f"Unexpected combined shape: {cellranger.shape}")
    annotation = annotation_from_gtf(
        ROOT / cfg["reference"]["root"] / "genes/genes.gtf",
        gene_ids,
    )
    obs = pd.DataFrame(
        {
            "sample": sample_column,
            "barcode": barcode_column,
            "cellranger_rna_total_counts": axis_sum(cellranger, 1),
            "cellranger_rna_detected_genes": cellranger.getnnz(axis=1).astype(np.int32),
        },
        index=pd.Index(cell_ids, name="cell_id"),
    )
    var = pd.DataFrame(
        {
            "gene_symbol": gene_symbols.astype(str),
            "gene_id": gene_ids.astype(str),
            "chromosome": annotation["chromosome"].to_numpy(dtype=str),
            "start": annotation["start"].to_numpy(dtype=np.int64),
            "end": annotation["end"].to_numpy(dtype=np.int64),
            "strand": annotation["strand"].to_numpy(dtype=str),
        },
        index=unique_symbols(gene_symbols),
    )
    adata = ad.AnnData(X=velocity_total, obs=obs, var=var)
    for name, matrix in velocity_layers.items():
        adata.layers[name] = matrix
    adata.uns["starsolo"] = {
        "star_version": cfg["star"]["version"],
        "cellranger_version": cfg["starsolo"]["cellranger_version"],
        "reference": "refdata-gex-mm10-2020-A",
        "strand": "Reverse",
        "features": ["Gene", "Velocyto"],
        "sample_order": samples,
        "reference_checksums": {
            "fasta_sha256": cfg["reference"]["fasta_sha256"],
            "gtf_sha256": cfg["reference"]["gtf_sha256"],
        },
        "input_checksums": input_checksums,
        "parameters": {
            "soloType": "CB_UMI_Simple",
            "soloCBlen": 16,
            "soloUMIlen": 12,
            "soloBarcodeReadLength": 0,
            "soloInputSAMattrBarcodeSeq": ["CR", "UR"],
            "soloInputSAMattrBarcodeQual": ["CY", "UY"],
            "soloStrand": "Reverse",
            "soloFeatures": ["Gene", "Velocyto"],
            "soloCBmatchWLtype": "1MM_multi_Nbase_pseudocounts",
            "soloUMIfiltering": "MultiGeneUMI_CR",
            "soloUMIdedup": "1MM_CR",
            "soloCellFilter": "None",
            "clipAdapterType": "CellRanger4",
            "outFilterScoreMin": 30,
            "readFilesSAMattrKeep": "None",
            "outSAMtype": "None",
        },
    }

    final = ROOT / cfg["outputs"]["final_root"]
    final.mkdir(parents=True, exist_ok=True)
    h5ad = final / "cellranger_filtered_velocity.h5ad"
    loom = final / "cellranger_filtered_velocity.loom"
    adata.write_h5ad(h5ad, compression="gzip")
    write_loom(adata, loom)
    validate_pair(h5ad, loom)

    all_row = {
        "scope": "all",
        "n_cells": adata.n_obs,
        "n_genes": adata.n_vars,
        "cellranger_rna_total": int(cellranger.sum()),
        "spliced_total": int(velocity_layers["spliced"].sum()),
        "unspliced_total": int(velocity_layers["unspliced"].sum()),
        "ambiguous_total": int(velocity_layers["ambiguous"].sum()),
        "velocity_total": int(velocity_total.sum()),
        "velocity_to_cellranger_ratio": float(velocity_total.sum() / cellranger.sum()),
        "cell_total_spearman": spearman(axis_sum(cellranger, 1), axis_sum(velocity_total, 1)),
        "gene_total_spearman": spearman(axis_sum(cellranger, 0), axis_sum(velocity_total, 0)),
    }
    pd.DataFrame([all_row, *sample_rows]).to_csv(final / "qc_metrics.tsv", sep="\t", index=False)
    pd.DataFrame(sample_rows).to_csv(final / "sample_qc.tsv", sep="\t", index=False)
    both = velocity_layers["spliced"].astype(bool).multiply(velocity_layers["unspliced"].astype(bool))
    pd.DataFrame(
        {
            "gene_id": gene_ids.astype(str),
            "gene_symbol": gene_symbols.astype(str),
            "cellranger_rna_total": axis_sum(cellranger, 0),
            "spliced_total": axis_sum(velocity_layers["spliced"], 0),
            "unspliced_total": axis_sum(velocity_layers["unspliced"], 0),
            "ambiguous_total": axis_sum(velocity_layers["ambiguous"], 0),
            "velocity_total": axis_sum(velocity_total, 0),
            "n_cells_spliced": velocity_layers["spliced"].getnnz(axis=0),
            "n_cells_unspliced": velocity_layers["unspliced"].getnnz(axis=0),
            "n_cells_both": both.getnnz(axis=0),
        }
    ).to_csv(final / "gene_qc.tsv.gz", sep="\t", index=False)
    with (final / "run_info.yaml").open("w", encoding="utf-8") as handle:
        yaml.safe_dump(
            {
                "sample_order": samples,
                "cells": adata.n_obs,
                "genes": adata.n_vars,
                "star_version": cfg["star"]["version"],
                "cellranger_version": cfg["starsolo"]["cellranger_version"],
                "reference": "refdata-gex-mm10-2020-A",
                "soloStrand": "Reverse",
                "soloFeatures": ["Gene", "Velocyto"],
            },
            handle,
            sort_keys=False,
        )


if __name__ == "__main__":
    main()
