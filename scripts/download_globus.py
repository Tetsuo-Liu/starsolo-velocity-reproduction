#!/usr/bin/env python3
"""Download the selected Rutgers files with one Globus batch per sample."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shlex
import subprocess

import yaml


ROOT = Path(__file__).resolve().parents[1]


def load_config(path: Path) -> dict:
    with path.open(encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def local_collection() -> str:
    result = subprocess.run(
        ["globus", "endpoint", "local-id"],
        check=True,
        capture_output=True,
        text=True,
    )
    return result.stdout.strip()


def endpoint_path(local_path: Path) -> str:
    relative = local_path.resolve().relative_to(Path.home().resolve())
    return f"/~/{relative.as_posix()}"


def transfer(entries: list[tuple[str, Path]], *, source: str, label: str) -> None:
    destination = local_collection()
    batch = "".join(
        f"{shlex.quote('/' + source_path.lstrip('/'))} "
        f"{shlex.quote(endpoint_path(destination_path))}\n"
        for source_path, destination_path in entries
    )
    for _, destination_path in entries:
        destination_path.parent.mkdir(parents=True, exist_ok=True)
    submitted = subprocess.run(
        [
            "globus",
            "transfer",
            source,
            destination,
            "--batch",
            "-",
            "--label",
            label,
            "--verify-checksum",
            "--format",
            "json",
        ],
        input=batch,
        check=True,
        capture_output=True,
        text=True,
    )
    task_id = json.loads(submitted.stdout)["task_id"]
    subprocess.run(
        ["globus", "task", "wait", task_id, "--polling-interval", "10"],
        check=True,
    )
    for _, destination_path in entries:
        if not destination_path.is_file():
            raise FileNotFoundError(destination_path)


def sample_entries(cfg: dict, sample: str) -> list[tuple[str, Path]]:
    remote = f"{cfg['globus']['cellranger_root']}/{sample}/count"
    local = ROOT / cfg["globus"]["data_root"] / "cellranger" / sample / "count"
    names = (
        "sample_alignments.bam",
        "sample_alignments.bam.bai",
        "sample_filtered_feature_bc_matrix.h5",
    )
    return [(f"{remote}/{name}", local / name) for name in names]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--sample")
    group.add_argument("--legacy", action="store_true")
    args = parser.parse_args()
    cfg = load_config(args.config)
    source = cfg["globus"]["source_collection"]
    if args.sample:
        if args.sample not in cfg["samples"]:
            raise ValueError(f"Unknown sample: {args.sample}")
        entries = sample_entries(cfg, args.sample)
        label = f"STARsolo inputs: {args.sample}"
    else:
        entries = [
            (
                cfg["globus"]["legacy_loom"],
                ROOT / cfg["diagnosis"]["legacy_loom"],
            )
        ]
        label = "STARsolo diagnosis: CpG24h legacy loom"
    transfer(entries, source=source, label=label)


if __name__ == "__main__":
    main()
