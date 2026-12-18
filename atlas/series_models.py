#!/usr/bin/env python3
"""Series in which each atlas model predicted at least one group.

A one-model signature is right far more often when the other model predicted no
groups at all in that series than when it grouped the series differently, so the
confidence label needs to know which case each signature is. This lists every
(series, model) pair with one or more predicted groups in the bundle.

Reads the same prediction folders as build_atlas_input.R, named <source>__<model>.
A series whose output had
no data rows has no file there, so it counts as no groups. A model that ran to its
token limit on a series still counts, though build_atlas_input.R drops its groups,
as its output is no evidence that the series has none.

Writes a TSV with columns accession, model (as in the atlas model column) and groups.

Usage: series_models.py <out.tsv> <prediction folder>...
"""
import csv
import re
import sys
from pathlib import Path

MODELS = {"magistral": "Magistral", "qwen30b": "Qwen3-finetuned"}


def main(out, *folders):
    counts = {}
    for folder in folders:
        model = MODELS[Path(folder).name.split("__")[1]]
        for path in Path(folder).glob("normalized_GSE*.tsv"):
            accession = re.match(r"normalized_(GSE\d+)_", path.name).group(1)
            with open(path, newline="") as fh:
                groups = len(list(csv.DictReader(fh, delimiter="\t")))
            if groups:
                key = (accession, model)
                counts[key] = counts.get(key, 0) + groups

    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["accession", "model", "groups"])
        for (accession, model), n in sorted(counts.items()):
            w.writerow([accession, model, n])
    print(f"{len(counts)} series-model pairs written to {out}")


if __name__ == "__main__":
    main(*sys.argv[1:])
