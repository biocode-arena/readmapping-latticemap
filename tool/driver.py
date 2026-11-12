#!/usr/bin/env python3
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def main():
    binary, ref, manifest, output, threads = sys.argv[1:6]
    manifest = Path(manifest).resolve()
    with manifest.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 1:
        raise SystemExit("manifest must contain exactly one sample")
    tech = rows[0]["tech"].strip().lower()
    files = [manifest.parent / item for item in rows[0]["files"].split(",")]
    if tech == "illumina" and len(files) != 2:
        raise SystemExit("illumina manifest must name two FASTQ files")
    if tech in ("ont", "hifi") and len(files) != 1:
        raise SystemExit("long-read manifest must name one FASTQ file")

    script_dir = Path(__file__).resolve().parent
    temp_parent = Path(output).resolve().parent
    temp_dir = Path(tempfile.mkdtemp(prefix=".latticemap-", dir=temp_parent))
    fifos = [temp_dir / f"reads-{i}.fq" for i in range(len(files))]
    producers = []
    try:
        for fifo in fifos:
            os.mkfifo(fifo)
        for source, fifo in zip(files, fifos):
            producers.append(subprocess.Popen(
                [sys.executable, str(script_dir / "decompress.py"),
                 str(source), str(fifo)]))
        command = [binary, str(Path(ref).resolve()), tech]
        command.extend(str(path) for path in fifos)
        command.extend([str(Path(output).resolve()), str(threads)])
        result = subprocess.run(command)
        for process in producers:
            if process.poll() is None and result.returncode != 0:
                process.terminate()
            code = process.wait()
            if code and result.returncode == 0:
                result = subprocess.CompletedProcess(command, code)
        raise SystemExit(result.returncode)
    finally:
        for process in producers:
            if process.poll() is None:
                process.terminate()
        shutil.rmtree(temp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()

