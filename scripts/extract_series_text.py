#!/usr/bin/env python3
"""Write the series text the gene-name rules read, for each model input dataset, to one file.

One JSON line per dataset and series: {"dataset", "accession", "text"}, where text is the
series' sample table as apply_gene_name_rules.py takes it from the prompt.

Usage: extract_series_text.py <out.jsonl.gz> <dataset dir>...
"""
import gzip
import json
import os
import sys

from apply_gene_name_rules import series_text


def main():
    out, dirs = sys.argv[1], sys.argv[2:]
    with gzip.open(out, "wt", encoding="utf-8") as fh:
        for d in dirs:
            name = os.path.basename(os.path.normpath(d))
            text = series_text(d)
            for accession in sorted(text):
                fh.write(json.dumps({"dataset": name, "accession": accession, "text": text[accession]}) + "\n")
            print(f"{name}: {len(text)} series")


if __name__ == "__main__":
    main()
