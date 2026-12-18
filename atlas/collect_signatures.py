#!/usr/bin/env python3
"""Unpack the ATLAS_SIGNATURES archives of one source into the folders make-data.R reads,
and gather their per-signature QC into one table with a source column.

Writes <sig dir>/<method>/<sig_id><suffix> and <qc.tsv>.

Usage: collect_signatures.py <sig dir> <qc.tsv> <source> <archive>...
"""
import csv
import io
import os
import sys
import tarfile

METHODS = ["limma_fc", "limma_padj", "limma_sva_fc", "limma_sva_padj", "chrdir", "chrdir_sva"]


def main(sig_dir, qc_out, source, *archives):
    for m in METHODS:
        os.makedirs(f"{sig_dir}/{m}", exist_ok=True)
    qc, n = [], 0
    for archive in sorted(archives):
        with tarfile.open(archive) as tar:
            for member in tar:
                parts = os.path.normpath(member.name).split("/")
                if not member.isfile() or len(parts) != 2:
                    continue
                folder, name = parts
                data = tar.extractfile(member).read()
                if folder in METHODS:
                    with open(f"{sig_dir}/{folder}/{name}", "xb") as fh:
                        fh.write(data)
                    n += 1
                elif folder == "qc" and name.endswith("_qc.txt"):
                    for row in csv.DictReader(io.StringIO(data.decode()), delimiter="\t"):
                        qc.append({**row, "source": source})
    if not qc:
        sys.exit(f"No QC rows in the {source} archives")
    with open(qc_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(qc[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(qc, key=lambda r: r["sig_id"]))
    print(f"{source}: {n} signature files, {len(qc)} QC rows")


if __name__ == "__main__":
    main(*sys.argv[1:])
