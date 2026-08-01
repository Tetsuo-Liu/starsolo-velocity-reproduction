"""Small I/O helpers for Cell Ranger, STARsolo, AnnData, and loom."""

from __future__ import annotations

from dataclasses import dataclass
import gzip
import hashlib
from pathlib import Path
import re

import anndata as ad
from anndata.utils import make_index_unique
import h5py
import loompy
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from scipy.stats import spearmanr


GTF_ATTRIBUTE = re.compile(r'(\S+) "([^"]+)"')


@dataclass(frozen=True)
class Counts:
    barcodes: pd.Index
    gene_ids: pd.Index
    gene_symbols: pd.Index
    matrix: sparse.csr_matrix


@dataclass(frozen=True)
class Velocity:
    barcodes: pd.Index
    gene_ids: pd.Index
    gene_symbols: pd.Index
    spliced: sparse.csr_matrix
    unspliced: sparse.csr_matrix
    ambiguous: sparse.csr_matrix

    @property
    def total(self) -> sparse.csr_matrix:
        return (self.spliced + self.unspliced + self.ambiguous).tocsr()


def decode(values) -> list[str]:
    return [value.decode() if isinstance(value, bytes) else str(value) for value in values]


def normalize_barcode(value: str) -> str:
    barcode = str(value).strip().rsplit(":", 1)[-1]
    return barcode if barcode.endswith("-1") else f"{barcode}-1"


def integer_csr(matrix, shape: tuple[int, int], label: str) -> sparse.csr_matrix:
    result = sparse.csr_matrix(matrix)
    if result.shape != shape:
        raise ValueError(f"{label}: expected {shape}, found {result.shape}")
    if result.data.size and (
        (result.data < 0).any() or not np.equal(result.data, np.rint(result.data)).all()
    ):
        raise ValueError(f"{label}: counts must be non-negative integers")
    result.data = np.rint(result.data).astype(np.int32)
    return result.astype(np.int32, copy=False)


def read_cellranger(path: Path) -> Counts:
    with h5py.File(path, "r") as handle:
        group = handle["matrix"]
        features = group["features"]
        keep = np.asarray(decode(features["feature_type"][:])) == "Gene Expression"
        ids = np.asarray(decode(features["id"][:]))[keep]
        symbols = np.asarray(decode(features["name"][:]))[keep]
        barcodes = pd.Index([normalize_barcode(x) for x in decode(group["barcodes"][:])])
        matrix = sparse.csc_matrix(
            (group["data"][:], group["indices"][:], group["indptr"][:]),
            shape=tuple(int(x) for x in group["shape"][:]),
        )[keep, :].T
    gene_ids = pd.Index(ids, name="gene_id")
    if barcodes.has_duplicates or gene_ids.has_duplicates:
        raise ValueError(f"Duplicate barcode or Ensembl ID in {path}")
    return Counts(
        barcodes=barcodes,
        gene_ids=gene_ids,
        gene_symbols=pd.Index(symbols, name="gene_symbol"),
        matrix=integer_csr(matrix, (len(barcodes), len(gene_ids)), str(path)),
    )


def first(parent: Path, name: str) -> Path:
    for path in (parent / name, parent / f"{name}.gz"):
        if path.is_file():
            return path
    raise FileNotFoundError(parent / name)


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open(encoding="utf-8")


def read_starsolo(root: Path) -> Velocity:
    raw = root / "Solo.out/Velocyto/raw"
    with open_text(first(raw, "barcodes.tsv")) as handle:
        barcodes = pd.Index([normalize_barcode(line.split("\t", 1)[0]) for line in handle if line.strip()])
    with open_text(first(raw, "features.tsv")) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle if line.strip()]
    gene_ids = pd.Index([row[0] for row in rows], name="gene_id")
    symbols = pd.Index([row[1] for row in rows], name="gene_symbol")
    shape = (len(barcodes), len(gene_ids))

    def layer(name: str) -> sparse.csr_matrix:
        return integer_csr(mmread(first(raw, f"{name}.mtx")).T, shape, f"{root}:{name}")

    return Velocity(barcodes, gene_ids, symbols, layer("spliced"), layer("unspliced"), layer("ambiguous"))


def align_velocity(velocity: Velocity, reference: Counts, sample: str) -> Velocity:
    if set(velocity.barcodes) != set(reference.barcodes):
        raise ValueError(f"{sample}: STARsolo and Cell Ranger barcode sets differ")
    if set(velocity.gene_ids) != set(reference.gene_ids):
        raise ValueError(f"{sample}: STARsolo and Cell Ranger Ensembl ID sets differ")
    rows = velocity.barcodes.get_indexer(reference.barcodes)
    columns = velocity.gene_ids.get_indexer(reference.gene_ids)

    def reorder(matrix):
        return matrix[rows, :][:, columns].tocsr()

    return Velocity(
        reference.barcodes,
        reference.gene_ids,
        reference.gene_symbols,
        reorder(velocity.spliced),
        reorder(velocity.unspliced),
        reorder(velocity.ambiguous),
    )


def read_legacy_loom(path: Path) -> Velocity:
    with h5py.File(path, "r") as handle:
        barcodes = pd.Index([normalize_barcode(x) for x in decode(handle["col_attrs/CellID"][:])])
        gene_ids = pd.Index(decode(handle["row_attrs/Accession"][:]), name="gene_id")
        symbol_key = "GeneSymbol" if "GeneSymbol" in handle["row_attrs"] else "Gene"
        symbols = pd.Index(decode(handle[f"row_attrs/{symbol_key}"][:]), name="gene_symbol")
        shape = (len(barcodes), len(gene_ids))
        layers = [
            integer_csr(handle[f"layers/{name}"][:].T, shape, f"{path}:{name}")
            for name in ("spliced", "unspliced", "ambiguous")
        ]
    return Velocity(barcodes, gene_ids, symbols, *layers)


def annotation_from_gtf(path: Path, gene_ids: pd.Index) -> pd.DataFrame:
    wanted = set(gene_ids)
    records: dict[str, dict[str, object]] = {}
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            attrs = dict(GTF_ATTRIBUTE.findall(fields[8]))
            gene_id = attrs.get("gene_id")
            if gene_id not in wanted:
                continue
            if gene_id not in records:
                records[gene_id] = {
                    "chromosome": fields[0],
                    "start": int(fields[3]),
                    "end": int(fields[4]),
                    "strand": fields[6],
                }
            else:
                records[gene_id]["start"] = min(records[gene_id]["start"], int(fields[3]))
                records[gene_id]["end"] = max(records[gene_id]["end"], int(fields[4]))
    missing = gene_ids.difference(pd.Index(records))
    if len(missing):
        raise ValueError(f"GTF is missing {len(missing)} Ensembl IDs")
    return pd.DataFrame.from_dict(records, orient="index").loc[gene_ids]


def axis_sum(matrix, axis: int) -> np.ndarray:
    return np.asarray(matrix.sum(axis=axis, dtype=np.int64)).ravel()


def spearman(left: np.ndarray, right: np.ndarray) -> float:
    return float(spearmanr(left, right).statistic)


def unique_symbols(symbols: pd.Index) -> pd.Index:
    return make_index_unique(pd.Index(symbols.astype(str), name="gene"))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(8 * 1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def write_loom(adata: ad.AnnData, path: Path, batch_size: int = 128) -> None:
    rows = {
        "Gene": adata.var_names.to_numpy(dtype=str),
        "GeneSymbol": adata.var["gene_symbol"].to_numpy(dtype=str),
        "Accession": adata.var["gene_id"].to_numpy(dtype=str),
        "Chromosome": adata.var["chromosome"].to_numpy(dtype=str),
        "Start": adata.var["start"].to_numpy(dtype=np.int64),
        "End": adata.var["end"].to_numpy(dtype=np.int64),
        "Strand": adata.var["strand"].to_numpy(dtype=str),
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    with loompy.new(str(path)) as dataset:
        for start in range(0, adata.n_obs, batch_size):
            stop = min(start + batch_size, adata.n_obs)
            layers = {"": sparse.csr_matrix(adata.X[start:stop]).T.toarray().astype(np.int32)}
            for name in ("spliced", "unspliced", "ambiguous"):
                layers[name] = sparse.csr_matrix(adata.layers[name][start:stop]).T.toarray().astype(np.int32)
            columns = {
                "CellID": adata.obs_names[start:stop].to_numpy(dtype=str),
                "Sample": adata.obs["sample"].iloc[start:stop].to_numpy(dtype=str),
                "Barcode": adata.obs["barcode"].iloc[start:stop].to_numpy(dtype=str),
                "CellRangerRNATotalCounts": adata.obs["cellranger_rna_total_counts"].iloc[start:stop].to_numpy(dtype=np.int64),
                "CellRangerRNADetectedGenes": adata.obs["cellranger_rna_detected_genes"].iloc[start:stop].to_numpy(dtype=np.int32),
            }
            dataset.add_columns(layers, columns, row_attrs=rows if start == 0 else None)


def validate_pair(h5ad_path: Path, loom_path: Path, batch_size: int = 128) -> None:
    adata = ad.read_h5ad(h5ad_path)
    with loompy.connect(str(loom_path), mode="r") as dataset:
        if str(dataset.attrs["LOOM_SPEC_VERSION"]) != "3.0.0":
            raise ValueError("loom file is not loom spec 3.0")
        if dataset.shape != (adata.n_vars, adata.n_obs):
            raise ValueError("H5AD and loom shapes differ")
        if not np.array_equal(np.asarray(dataset.ca.CellID).astype(str), adata.obs_names.astype(str)):
            raise ValueError("H5AD and loom cell order differs")
        if not np.array_equal(np.asarray(dataset.ra.Accession).astype(str), adata.var["gene_id"].to_numpy(dtype=str)):
            raise ValueError("H5AD and loom gene order differs")
        for start in range(0, adata.n_obs, batch_size):
            stop = min(start + batch_size, adata.n_obs)
            expected = sparse.csr_matrix(adata.X[start:stop]).T.toarray()
            if not np.array_equal(dataset[:, start:stop], expected):
                raise ValueError("H5AD X and loom main matrix differ")
            for name in ("spliced", "unspliced", "ambiguous"):
                expected = sparse.csr_matrix(adata.layers[name][start:stop]).T.toarray()
                if not np.array_equal(dataset.layers[name][:, start:stop], expected):
                    raise ValueError(f"H5AD and loom {name} layers differ")
