#!/usr/bin/env python3
"""Build the STAR index, stream a Cell Ranger BAM, and run STARsolo."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import time

import pysam
import yaml

from velocity_io import align_velocity, read_cellranger, read_starsolo, sha256


ROOT = Path(__file__).resolve().parents[1]


def config(path: Path) -> dict:
    with path.open(encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def path(value: str) -> Path:
    return (ROOT / value).resolve()


def build_index(args) -> None:
    cfg = config(args.config)
    star = path(cfg["star"]["root"]) / "bin/Linux_x86_64_static/STAR"
    fasta = path(cfg["reference"]["root"]) / "fasta/genome.fa"
    gtf = path(cfg["reference"]["root"]) / "genes/genes.gtf"
    output = path(cfg["index"]["root"])
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix=".index.", dir=output.parent))
    command = [
        str(star),
        "--runMode", "genomeGenerate",
        "--runThreadN", str(args.threads),
        "--genomeDir", str(temporary),
        "--genomeFastaFiles", str(fasta),
        "--sjdbGTFfile", str(gtf),
        "--genomeSAsparseD", str(cfg["index"]["genome_sasparse_d"]),
        "--outFileNamePrefix", f"{temporary}/",
    ]
    try:
        subprocess.run(command, cwd=ROOT, check=True)
        with (temporary / "reference_checksums.yaml").open("w", encoding="utf-8") as handle:
            yaml.safe_dump(
                {
                    "star_version": cfg["star"]["version"],
                    "fasta_sha256": sha256(fasta),
                    "gtf_sha256": sha256(gtf),
                    "genomeSAsparseD": cfg["index"]["genome_sasparse_d"],
                },
                handle,
                sort_keys=False,
            )
        if output.exists():
            shutil.rmtree(output)
        os.replace(temporary, output)
    finally:
        shutil.rmtree(temporary, ignore_errors=True)


def stream_bam(bam: Path) -> None:
    try:
        pysam.view("-h", "-F", "0x100", str(bam), catch_stdout=False)
    except pysam.SamtoolsError as error:
        if "Broken pipe" not in str(error):
            raise


def run_sample(args) -> None:
    cfg = config(args.config)
    if args.sample not in cfg["samples"]:
        raise ValueError(f"Unknown sample: {args.sample}")
    data = path(cfg["globus"]["data_root"]) / "cellranger" / args.sample / "count"
    bam = data / "sample_alignments.bam"
    filtered_h5 = data / "sample_filtered_feature_bc_matrix.h5"
    reference = read_cellranger(filtered_h5)
    output = path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix=f".{args.sample}.", dir=output.parent))
    run_root = temporary / args.sample
    run_root.mkdir()
    whitelist = run_root / "cellranger_filtered_whitelist.txt"
    whitelist.write_text(
        "\n".join(barcode.removesuffix("-1") for barcode in reference.barcodes) + "\n",
        encoding="utf-8",
    )
    star = path(cfg["star"]["root"]) / "bin/Linux_x86_64_static/STAR"
    command = [
        str(star),
        "--genomeDir", str(path(cfg["index"]["root"])),
        "--genomeLoad", "NoSharedMemory",
        "--runThreadN", str(args.threads),
        "--readFilesIn", str(bam),
        "--readFilesType", "SAM", "SE",
        "--readFilesCommand", sys.executable, str(Path(__file__).resolve()), "stream",
        "--soloType", "CB_UMI_Simple",
        "--soloCBwhitelist", str(whitelist),
        "--soloCBlen", "16",
        "--soloUMIlen", "12",
        "--soloBarcodeReadLength", "0",
        "--soloInputSAMattrBarcodeSeq", "CR", "UR",
        "--soloInputSAMattrBarcodeQual", "CY", "UY",
        "--soloStrand", args.strand,
        "--soloFeatures", "Gene", "Velocyto",
        "--soloCBmatchWLtype", "1MM_multi_Nbase_pseudocounts",
        "--soloUMIfiltering", "MultiGeneUMI_CR",
        "--soloUMIdedup", "1MM_CR",
        "--soloCellFilter", "None",
        "--clipAdapterType", "CellRanger4",
        "--outFilterScoreMin", "30",
        "--readFilesSAMattrKeep", "None",
        "--outSAMtype", "None",
        "--outFileNamePrefix", f"{run_root}/",
        "--outTmpDir", str(run_root / "STARtmp"),
    ]
    started = time.monotonic()
    try:
        subprocess.run(command, cwd=ROOT, check=True)
        align_velocity(read_starsolo(run_root), reference, args.sample)
        raw = run_root / "Solo.out/Velocyto/raw"
        for name in ("barcodes.tsv", "features.tsv"):
            linked = raw / name
            if linked.is_symlink():
                contents = linked.read_bytes()
                linked.unlink()
                linked.write_bytes(contents)
        shutil.rmtree(run_root / "Solo.out/Gene")
        (run_root / "command.txt").write_text(shlex.join(command) + "\n", encoding="utf-8")
        with (run_root / "run_info.yaml").open("w", encoding="utf-8") as handle:
            yaml.safe_dump(
                {
                    "sample": args.sample,
                    "strand": args.strand,
                    "timestamp_utc": datetime.now(timezone.utc).isoformat(),
                    "duration_seconds": round(time.monotonic() - started, 3),
                    "star_version": cfg["star"]["version"],
                    "cellranger_version": cfg["starsolo"]["cellranger_version"],
                    "pysam_version": pysam.__version__,
                    "command": shlex.join(command),
                    "input_checksums": {
                        "bam_sha256": sha256(bam),
                        "filtered_h5_sha256": sha256(filtered_h5),
                    },
                },
                handle,
                sort_keys=False,
            )
        if output.exists():
            shutil.rmtree(output)
        os.replace(run_root, output)
    finally:
        shutil.rmtree(temporary, ignore_errors=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    index = subparsers.add_parser("index")
    index.add_argument("--config", type=Path, required=True)
    index.add_argument("--threads", type=int, required=True)
    run = subparsers.add_parser("run")
    run.add_argument("--config", type=Path, required=True)
    run.add_argument("--sample", required=True)
    run.add_argument("--strand", choices=("Forward", "Reverse"), required=True)
    run.add_argument("--threads", type=int, required=True)
    run.add_argument("--output", required=True)
    stream = subparsers.add_parser("stream")
    stream.add_argument("bam", type=Path)
    args = parser.parse_args()
    if args.command == "index":
        build_index(args)
    elif args.command == "run":
        run_sample(args)
    else:
        stream_bam(args.bam)


if __name__ == "__main__":
    main()
