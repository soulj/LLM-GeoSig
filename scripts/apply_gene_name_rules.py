#!/usr/bin/env python3
"""Apply the fixed gene-name rules of gene_lookup.py to finished normaliser output, without a GPU.

The rules read each series' sample table, from the model's input dataset (--dataset-path)
or from the series_text.jsonl.gz that extract_series_text.py writes (--series-text with
--dataset), which is the same text without the 1.4 GB of prompts.
"""
import argparse
import csv
import gzip
import json
import re
import sys
from pathlib import Path

from gene_lookup import TargetRules

GENE_COLS = ["target_id", "entrez_id", "biotype", "host_gene"]


def series_text(dataset_path):
    """{accession: series title, summary and sample table}. The last table in the
    user message is the series; the earlier ones are the prompt's fixed examples."""
    from datasets import load_from_disk
    text = {}
    for split in load_from_disk(dataset_path).values():
        for example in split:
            for message in example["messages"]:
                if message["role"] == "user":
                    tables = re.findall(r"Here is your sample table\.(.+?)--- END TABLE ---",
                                        message["content"], re.DOTALL)
                    if tables:
                        text[example["metadata"]["accession"]] = tables[-1]
    return text


def series_text_file(path, dataset):
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        rows = (json.loads(line) for line in fh)
        text = {r["accession"]: r["text"] for r in rows if r["dataset"] == dataset}
    if not text:
        sys.exit(f"No series text for dataset {dataset} in {path}")
    return text


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--target-refs", required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--dataset-path")
    source.add_argument("--series-text")
    parser.add_argument("--dataset", help="dataset name in --series-text")
    args = parser.parse_args()
    if args.series_text and not args.dataset:
        parser.error("--series-text needs --dataset")
    csv.field_size_limit(sys.maxsize)

    rules = TargetRules(args.target_refs)
    text = (series_text_file(args.series_text, args.dataset) if args.series_text
            else series_text(args.dataset_path))
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True)
    changes = []
    for path in sorted(Path(args.input_dir).glob("normalized_GSE*.tsv")):
        accession = re.search(r"GSE\d+", path.name).group()
        with open(path, newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            fields = reader.fieldnames
            rows = list(reader)
        for row in rows:
            raw = row["perturbed_gene"].strip()
            result = rules.known_name(raw, text.get(accession, ""))
            if not result and row["normalization_method"] in ("llm", "unmatched"):
                result = rules.approved_name(raw)
                if not result and not row["target_id"]:
                    result = rules.unique_alias(raw)
            if not result or result["target_id"] == row["target_id"]:
                continue
            changes.append({"accession": accession, "raw": raw, "old_gene": row["normalized_gene"],
                            "old_target": row["target_id"], "old_method": row["normalization_method"],
                            "new_gene": result["normalized_gene"], "new_target": result["target_id"],
                            "new_method": result["method"], "model": Path(args.input_dir).name})
            row["normalized_gene"] = result["normalized_gene"]
            row["normalization_method"] = result["method"]
            row["normalization_reasoning"] = result["reasoning"]
            for col in GENE_COLS:
                row[col] = result.get(col, "")
        with open(out_dir / path.name, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with open(out_dir / "gene_name_changes.tsv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", lineterminator="\n", fieldnames=[
            "model", "accession", "raw", "old_gene", "old_target", "old_method",
            "new_gene", "new_target", "new_method"])
        writer.writeheader()
        writer.writerows(changes)
    print(f"{args.input_dir}: {len(changes)} rows changed")


if __name__ == "__main__":
    main()
