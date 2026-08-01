#!/usr/bin/env python3
"""Download and verify the pinned STAR release or Cell Ranger reference."""

from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import shutil
import tarfile
import tempfile
import urllib.request

import yaml


ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(8 * 1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def download(url: str, path: Path) -> None:
    request = urllib.request.Request(url, headers={"User-Agent": "starsolo-velocity-reproduction"})
    with urllib.request.urlopen(request) as response, path.open("wb") as output:
        shutil.copyfileobj(response, output, length=8 * 1024 * 1024)


def extract(archive: Path, destination: Path) -> None:
    destination = destination.resolve()
    with tarfile.open(archive, "r:gz") as handle:
        for member in handle.getmembers():
            target = (destination / member.name).resolve()
            if target != destination and destination not in target.parents:
                raise ValueError(f"Unsafe archive member: {member.name}")
        handle.extractall(destination)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("resource", choices=("reference", "star"))
    args = parser.parse_args()
    with args.config.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    resource = cfg[args.resource]
    output = (ROOT / resource["root"]).resolve()
    required = (
        [output / "fasta/genome.fa", output / "genes/genes.gtf"]
        if args.resource == "reference"
        else [output / "bin/Linux_x86_64_static/STAR"]
    )
    if all(path.is_file() for path in required):
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix=f".{output.name}.", dir=output.parent))
    try:
        archive = temporary / "resource.tar.gz"
        download(resource["url"], archive)
        if sha256(archive) != resource["archive_sha256"]:
            raise ValueError(f"Unexpected SHA-256 for {resource['url']}")
        if args.resource == "reference" and archive.stat().st_size != resource["archive_size"]:
            raise ValueError("Unexpected Cell Ranger reference archive size")
        unpacked = temporary / "unpacked"
        unpacked.mkdir()
        extract(archive, unpacked)
        top = unpacked / (
            "refdata-gex-mm10-2020-A"
            if args.resource == "reference"
            else f"STAR-{resource['version']}"
        )
        if args.resource == "reference":
            if sha256(top / "fasta/genome.fa") != resource["fasta_sha256"]:
                raise ValueError("Unexpected FASTA SHA-256")
            if sha256(top / "genes/genes.gtf") != resource["gtf_sha256"]:
                raise ValueError("Unexpected GTF SHA-256")
        else:
            star = top / "bin/Linux_x86_64_static/STAR"
            star.chmod(star.stat().st_mode | 0o111)
        with (top / "acquisition.yaml").open("w", encoding="utf-8") as handle:
            yaml.safe_dump(
                {"url": resource["url"], "archive_sha256": resource["archive_sha256"]},
                handle,
                sort_keys=False,
            )
        if output.exists():
            shutil.rmtree(output)
        os.replace(top, output)
    finally:
        shutil.rmtree(temporary, ignore_errors=True)


if __name__ == "__main__":
    main()
