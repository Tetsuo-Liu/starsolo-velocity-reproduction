#!/usr/bin/env python3
"""Compare CpG24h Cell Ranger RNA with legacy and STARsolo velocity totals."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from velocity_io import axis_sum, read_cellranger, read_legacy_loom, read_starsolo, spearman


ROOT = Path(__file__).resolve().parents[1]
COLOR = "#315F7D"


@dataclass(frozen=True)
class Comparison:
    label: str
    cell_totals: np.ndarray
    gene_ids: pd.Index
    gene_totals: np.ndarray


def clean(axis: plt.Axes) -> None:
    axis.spines[["top", "right"]].set_visible(False)
    axis.spines[["left", "bottom"]].set_color("#777777")
    axis.tick_params(colors="#333333")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    with args.config.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    sample = cfg["diagnosis"]["sample"]
    cellranger = read_cellranger(
        ROOT / cfg["globus"]["data_root"] / "cellranger" / sample / "count/sample_filtered_feature_bc_matrix.h5"
    )
    methods = [
        ("Current loom", read_legacy_loom(ROOT / cfg["diagnosis"]["legacy_loom"])),
        ("STARsolo Forward", read_starsolo(ROOT / cfg["outputs"]["work_root"] / "Forward" / sample)),
        ("STARsolo Reverse", read_starsolo(ROOT / cfg["outputs"]["work_root"] / "Reverse" / sample)),
    ]
    cells = cellranger.barcodes
    for _, method in methods:
        cells = cells[cells.isin(method.barcodes)]
    reference_rows = cellranger.barcodes.get_indexer(cells)
    reference_cell_totals = axis_sum(cellranger.matrix[reference_rows, :], 1)
    comparisons: list[Comparison] = []
    for label, method in methods:
        selected = method.total[method.barcodes.get_indexer(cells), :]
        comparisons.append(
            Comparison(label, axis_sum(selected, 1), method.gene_ids, axis_sum(selected, 0))
        )

    common_genes = cellranger.gene_ids
    for method in comparisons:
        common_genes = common_genes[common_genes.isin(method.gene_ids)]
    reference_gene_totals = axis_sum(
        cellranger.matrix[reference_rows, :][:, cellranger.gene_ids.get_indexer(common_genes)], 0
    )
    aligned_gene_totals = {
        method.label: method.gene_totals[method.gene_ids.get_indexer(common_genes)]
        for method in comparisons
    }

    figures = ROOT / "figures"
    figures.mkdir(exist_ok=True)
    totals = np.asarray(
        [reference_cell_totals.sum(), *[item.cell_totals.sum() for item in comparisons]],
        dtype=np.int64,
    )
    labels = ["Cell Ranger RNA", *[item.label for item in comparisons]]
    values = totals / 1_000_000
    fig, axis = plt.subplots(figsize=(7.8, 3.5))
    positions = np.arange(4)
    axis.barh(positions, values, height=0.56, color=COLOR)
    axis.set_yticks(positions, labels)
    axis.invert_yaxis()
    axis.set_xlabel("Total counts (millions)")
    axis.set_title("Total counts · CpG24h", loc="left", pad=12)
    axis.tick_params(axis="y", length=0, pad=8)
    for position, value in zip(positions, values, strict=True):
        axis.text(value + values.max() * 0.015, position, f"{value:.2f}", va="center")
    axis.set_xlim(0, values.max() * 1.13)
    clean(axis)
    fig.subplots_adjust(left=0.31, right=0.96, top=0.83, bottom=0.20)
    fig.savefig(figures / "cpg24h_total_counts.png", dpi=220, facecolor="white")
    plt.close(fig)

    reference_thousands = reference_cell_totals / 1_000
    method_thousands = [item.cell_totals / 1_000 for item in comparisons]
    cell_limit = np.ceil(max(reference_thousands.max(), *(x.max() for x in method_thousands)) / 10) * 10
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 3.8), sharex=True, sharey=True)
    cell_correlations = {}
    for axis, item, values in zip(axes, comparisons, method_thousands, strict=True):
        rho = spearman(reference_cell_totals, item.cell_totals)
        cell_correlations[item.label] = rho
        axis.scatter(reference_thousands, values, s=8, alpha=0.28, color=COLOR, linewidths=0)
        axis.plot([0, cell_limit], [0, cell_limit], color="#888888", linewidth=0.8)
        axis.set(xlim=(0, cell_limit), ylim=(0, cell_limit), title=f"{item.label}\nρ = {rho:.3f}")
        axis.set_aspect("equal", adjustable="box")
        clean(axis)
    fig.suptitle("Cell totals · CpG24h", x=0.09, ha="left", y=0.98)
    fig.supxlabel("Cell Ranger RNA counts per cell (thousands)", y=0.03)
    fig.supylabel("S + U + A per cell (thousands)", x=0.025)
    fig.subplots_adjust(left=0.09, right=0.98, top=0.77, bottom=0.18, wspace=0.22)
    fig.savefig(figures / "cpg24h_cell_total_scatter.png", dpi=220, facecolor="white")
    plt.close(fig)

    reference_log = np.log10(reference_gene_totals + 1)
    method_logs = {label: np.log10(values + 1) for label, values in aligned_gene_totals.items()}
    gene_limit = np.ceil(max(reference_log.max(), *(values.max() for values in method_logs.values())))
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 4.0), sharex=True, sharey=True)
    gene_correlations = {}
    for axis, item in zip(axes, comparisons, strict=True):
        values = method_logs[item.label]
        gene_correlations[item.label] = spearman(reference_gene_totals, aligned_gene_totals[item.label])
        axis.scatter(reference_log, values, s=3, alpha=0.12, color=COLOR, linewidths=0)
        axis.plot([0, gene_limit], [0, gene_limit], color="#888888", linewidth=0.8)
        axis.set(xlim=(0, gene_limit), ylim=(0, gene_limit), title=item.label)
        axis.set_aspect("equal", adjustable="box")
        clean(axis)
    fig.suptitle("Gene totals · CpG24h", x=0.08, ha="left", y=0.98)
    fig.supxlabel("Cell Ranger RNA · log10(gene total + 1)", y=0.03)
    fig.supylabel("S + U + A · log10(gene total + 1)", x=0.025)
    fig.subplots_adjust(left=0.08, right=0.985, top=0.78, bottom=0.18, wspace=0.25)
    fig.savefig(figures / "cpg24h_gene_total_scatter.png", dpi=220, facecolor="white")
    plt.close(fig)

    rows = [
        {
            "comparison": "Cell Ranger RNA",
            "total_counts": int(totals[0]),
            "cell_total_spearman": 1.0,
            "gene_total_spearman": 1.0,
        }
    ]
    rows.extend(
        {
            "comparison": item.label,
            "total_counts": int(item.cell_totals.sum()),
            "cell_total_spearman": cell_correlations[item.label],
            "gene_total_spearman": gene_correlations[item.label],
        }
        for item in comparisons
    )
    metrics = ROOT / "work/diagnosis/diagnostic_metrics.tsv"
    metrics.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(metrics, sep="\t", index=False)


if __name__ == "__main__":
    main()
