import argparse
import glob
import json
import os
import re

import pandas as pd

# Per accession and source, whether signatures were made and if not why

parser = argparse.ArgumentParser(description="Summarise data and signature coverage per accession and source")
parser.add_argument("--accessions", nargs="*", default=[], help="files with an 'accession' column")
parser.add_argument("--metadata", nargs="*", default=[], help="sample metadata files with sig_id and accession columns")
parser.add_argument("--counts_dir", required=True)
parser.add_argument("--array_raw_dir", required=True)
parser.add_argument("--signatures_dir", required=True)
parser.add_argument("--out_dir", default=".")
args = parser.parse_args()

sigs = pd.concat([pd.read_csv(f, sep="\t", dtype=str, usecols=["sig_id", "accession"]) for f in args.metadata]
                 or [pd.DataFrame(columns=["sig_id", "accession"])]).drop_duplicates()
accessions = set(sigs["accession"])
for f in args.accessions:
    accessions |= set(pd.read_csv(f, sep="\t", dtype=str)["accession"].dropna())
accessions = sorted(a for a in accessions if re.fullmatch(r"GSE\d+", a))

counts = {}
for f in os.listdir(args.counts_dir) if os.path.isdir(args.counts_dir) else []:
    m = re.match(r"(GSE\d+)_(raw_counts_|archs4_counts\.tsv|array\.json)", f)
    if m:
        counts[(m.group(1), m.group(2))] = os.path.join(args.counts_dir, f)


def array_status(acc):
    if (acc, "array.json") in counts:
        j = json.load(open(counts[(acc, "array.json")]))
        info = {"platform": j.get("gpl"), "n_samples": j.get("n_samples"), "n_genes": j.get("n_genes")}
        if j.get("status") == "skipped":
            return "skipped", j["reason"], info
        return "data", "", info
    raw = os.path.join(args.array_raw_dir, acc)
    if os.path.exists(os.path.join(raw, "skipped.tsv")):
        s = pd.read_csv(os.path.join(raw, "skipped.tsv"), sep="\t", dtype=str, keep_default_na=False).iloc[0]
        return "skipped", s["reason"], {"platform": s["gpl"]}
    if os.path.exists(os.path.join(raw, "platform.tsv")):
        p = pd.read_csv(os.path.join(raw, "platform.tsv"), sep="\t", dtype=str).iloc[0]
        return "missing", "downloaded but not normalised (NORMALISE_ARRAYS not run, or its task failed)", \
            {"platform": p["gpl"], "n_samples": p["n_samples"]}
    return "missing", "not downloaded (PREFETCH_ARRAYS not run, or the GEO lookup or download failed)", {}


def file_status(acc, key, reason):
    return ("data", "", {}) if (acc, key) in counts else ("missing", reason, {})


sources = {
    "geo_counts":    lambda a: file_status(a, "raw_counts_", "no NCBI GEO counts (not RNA-seq, not processed by NCBI, or PREFETCH_COUNTS not run)"),
    "archs4_rnaseq": lambda a: file_status(a, "archs4_counts.tsv", "not in ARCHS4 (or PREFETCH_COUNTS not run with the ARCHS4 h5)"),
    "geo_array":     array_status,
}

sig_rows, rows = [], []
sigs_by_acc = sigs.groupby("accession")["sig_id"].apply(sorted).to_dict()
for acc in accessions:
    for source, status_of in sources.items():
        status, reason, info = status_of(acc)
        made = 0
        for sig_id in sigs_by_acc.get(acc, []):
            if status != "data":
                continue
            if os.path.exists(os.path.join(args.signatures_dir, source, "limma_fc", f"{sig_id}.txt")):
                sig_status, sig_reason = "made", ""
                made += 1
            elif os.path.exists(skipped := os.path.join(args.signatures_dir, source, "skipped", f"{sig_id}.txt")):
                sig_status, sig_reason = "skipped", open(skipped).read().strip()
            else:
                sig_status, sig_reason = "missing", "not run, or its task failed"
            sig_rows.append({"sig_id": sig_id, "accession": acc, "source": source, "status": sig_status, "reason": sig_reason})
        n_sigs = len(sigs_by_acc.get(acc, []))
        if status == "data" and n_sigs:
            status = "signatures" if made else "no signatures"
            if not made:
                reason = "; ".join(sorted(set(r["reason"] for r in sig_rows if r["accession"] == acc and r["source"] == source)))
        elif status == "data" and args.metadata:
            reason = "no signatures for this accession in the metadata"
        rows.append({"accession": acc, "source": source, "status": status, "reason": reason,
                     "n_signatures": n_sigs, "n_made": made, **info})

cols = ["accession", "source", "status", "reason", "platform", "n_samples", "n_genes", "n_signatures", "n_made"]
coverage = pd.DataFrame(rows, columns=cols)
# platform.tsv counts are read as strings, the array JSON ones as numbers
for c in ["n_samples", "n_genes"]:
    coverage[c] = pd.to_numeric(coverage[c]).astype("Int64")
coverage.to_csv(os.path.join(args.out_dir, "coverage.tsv"), sep="\t", index=False)
sig_table = pd.DataFrame(sig_rows, columns=["sig_id", "accession", "source", "status", "reason"])
sig_table.to_csv(os.path.join(args.out_dir, "coverage_signatures.tsv"), sep="\t", index=False)


# Drop per-series detail so reasons group
def reason_group(r):
    return re.sub(r" \(.*\)$|:.*$", "", r) if r else ""


summary = pd.concat([
    coverage.assign(level="accession", reason=coverage["reason"].map(reason_group)),
    sig_table.assign(level="signature", reason=sig_table["reason"].map(reason_group)),
]).groupby(["level", "source", "status", "reason"]).size().rename("n").reset_index()
summary.to_csv(os.path.join(args.out_dir, "coverage_summary.tsv"), sep="\t", index=False)
print(summary.to_string(index=False))
