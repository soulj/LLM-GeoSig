import argparse
import functools
import http.client
import io
import os
import re
import shutil
import urllib.request

import pandas as pd

# Download raw array files and the series matrix from GEO into <out_dir>/<GSE>/.
# platform.tsv is written last, so a folder without one is incomplete.

parser = argparse.ArgumentParser(description="Download raw Affymetrix, Agilent and Illumina array files for GEO series")
parser.add_argument("--accessions", required=True, help="file with an 'accession' column")
parser.add_argument("--out_dir", default=".")
parser.add_argument("--cache_dir", default="", help="skip series already downloaded here")
parser.add_argument("--chips", required=True, help="assets/array_chips.tsv, for the Illumina GPLs")
args = parser.parse_args()

accessions = pd.read_csv(args.accessions, sep="\t", dtype=str)["accession"]
accessions = sorted(set(accessions[accessions.str.fullmatch(r"GSE\d+", na=False)]))
chips = pd.read_csv(args.chips, sep="\t", dtype=str)
# Illumina chips are keyed by their GPL
illumina_gpls = set(chips.loc[chips["reader"] == "illumina", "chip"])


def geo_samples(acc):
    # The brief text view lists each sample's platform and supplementary files
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=gsm&form=text&view=brief"
    samples = {}
    for line in urllib.request.urlopen(url, timeout=120).read().decode("utf-8", "replace").splitlines():
        key, _, value = line.partition(" = ")
        if key == "^SAMPLE":
            gsm = value
            samples[gsm] = {"gpl": None, "channels": None, "seq": False, "idat": False, "cel": [], "txt": [], "text": []}
        elif key in ("!Sample_title", "!Sample_description", "!Sample_characteristics_ch1", "!Sample_source_name_ch1"):
            samples[gsm]["text"].append(value.replace("\t", " "))
        elif key == "!Sample_platform_id":
            samples[gsm]["gpl"] = value
        elif key == "!Sample_channel_count":
            samples[gsm]["channels"] = value
        elif key == "!Sample_library_strategy":
            samples[gsm]["seq"] = True
        elif key == "!Sample_supplementary_file" and re.search(r"\.idat(\.gz)?$", value, re.I):
            samples[gsm]["idat"] = True
        elif key == "!Sample_supplementary_file" and re.search(r"\.cel(\.gz)?$", value, re.I):
            samples[gsm]["cel"].append(value)
        elif key == "!Sample_supplementary_file" and re.search(r"\.txt(\.gz)?$", value, re.I):
            samples[gsm]["txt"].append(value)
    return samples


def series_files(acc):
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=brief"
    lines = urllib.request.urlopen(url, timeout=120).read().decode("utf-8", "replace").splitlines()
    return [l.partition(" = ")[2] for l in lines if l.startswith("!Series_supplementary_file")]


# BeadStudio 3 files use array addresses, linked to probe IDs through the GPL table
@functools.cache
def illumina_probe_ids(gpl):
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl}&targ=self&form=text&view=data"
    # GEO sometimes returns a page without the table or drops the connection, so try a few times
    for attempt in range(3):
        try:
            text = urllib.request.urlopen(url, timeout=1200).read().decode("utf-8", "replace")
        except (http.client.IncompleteRead, OSError) as e:
            print(f"{gpl}: platform table download failed ({e}), retrying")
            continue
        if "!platform_table_begin" in text:
            break
    else:
        raise RuntimeError(f"{gpl}: GEO returned no platform table")
    table = text.split("!platform_table_begin")[1].split("!platform_table_end")[0]
    table = pd.read_csv(io.StringIO(table), sep="\t", dtype=str, quoting=3)
    if "Array_Address_Id" not in table:
        return None
    return table[["ID", "Array_Address_Id"]].dropna()


def skip(acc, samples, reason):
    out = os.path.join(args.out_dir, acc)
    os.makedirs(out, exist_ok=True)
    gpls = ",".join(sorted(set(s["gpl"] for s in samples.values() if s["gpl"])))
    pd.DataFrame([{"gse": acc, "gpl": gpls, "reason": reason}]).to_csv(os.path.join(out, "skipped.tsv"), sep="\t", index=False)
    print(f"{acc}: {reason}, skipping")


for acc in accessions:
    if args.cache_dir and any(os.path.exists(os.path.join(args.cache_dir, acc, f)) for f in ("platform.tsv", "skipped.tsv")):
        print(f"{acc}: already in cache, skipping")
        continue

    try:
        samples = geo_samples(acc)
    except Exception as e:
        print(f"{acc}: GEO lookup failed ({e}), skipping")
        continue
    if not samples:
        print(f"{acc}: no samples returned by GEO, skipping")
        continue

    # One CEL or one-colour Agilent .txt per sample. Illumina GPLs are handled below.
    maker, kind = "Affymetrix", "cel"
    with_raw = {gsm: s for gsm, s in samples.items() if len(s["cel"]) == 1}
    if not with_raw:
        maker, kind = "Agilent", "txt"
        with_raw = {gsm: s for gsm, s in samples.items() if len(s["txt"]) == 1 and s["channels"] == "1" and s["gpl"] not in illumina_gpls}
    # Illumina: one series-level file with every sample's non-normalised signal
    raw_files = []
    if not with_raw:
        maker, kind = "Illumina", "series"
        try:
            raw_files = [f for f in series_files(acc) if re.search(r"(non.?normali[sz]ed|nonorm|raw|probe.?profile)[^/]*\.(txt|tsv)(\.gz)?$", f, re.I)]
        except Exception as e:
            print(f"{acc}: GEO lookup failed ({e}), skipping")
            continue
        with_raw = samples if raw_files else {}
    # Older Illumina series: one BeadStudio .txt per sample instead
    if not with_raw:
        kind = "txt"
        with_raw = {gsm: s for gsm, s in samples.items() if len(s["txt"]) == 1 and s["gpl"] in illumina_gpls}
    raw_reason = ""
    if not with_raw:
        if all(s["seq"] for s in samples.values()):
            skip(acc, samples, "sequencing, not an array")
            continue
        elif any(s["channels"] == "2" for s in samples.values()):
            skip(acc, samples, "two-colour array")
            continue
        elif any(s["idat"] for s in samples.values()):
            raw_reason = "Illumina IDAT files only"
        else:
            raw_reason = "no CEL, one-colour Agilent .txt or non-normalised Illumina file"
        # The submitter's processed values in the series matrix are used instead
        maker, kind = "series matrix", "matrix"
        with_raw = {gsm: s for gsm, s in samples.items() if not s["seq"]}

    # Keep the platform with the most samples
    gpls = pd.Series([s["gpl"] for s in with_raw.values()]).value_counts()
    gpl = gpls.index[0]
    keep = {gsm: s for gsm, s in with_raw.items() if s["gpl"] == gpl}
    if len(gpls) > 1:
        print(f"{acc}: on {len(gpls)} platforms, keeping {gpl} ({len(keep)} samples)")

    out = os.path.join(args.out_dir, acc)
    os.makedirs(out, exist_ok=True)
    try:
        if kind == "series":
            # Some series have one non-normalised file per platform
            raw_url = next((f for f in raw_files if gpl in f), raw_files[0]).replace("ftp://", "https://", 1)
            urllib.request.urlretrieve(raw_url, os.path.join(out, "non_normalized.txt" + (".gz" if raw_url.endswith(".gz") else "")))
            pd.DataFrame([{"gsm": gsm, "text": t} for gsm, s in keep.items() for t in s["text"]]).to_csv(
                os.path.join(out, "samples.tsv"), sep="\t", index=False)
        elif kind != "matrix":
            for gsm, s in keep.items():
                url = s[kind][0].replace("ftp://", "https://", 1)
                ext = (".CEL" if kind == "cel" else ".txt") + (".gz" if url.lower().endswith(".gz") else "")
                urllib.request.urlretrieve(url, os.path.join(out, gsm + ext))
            if maker == "Illumina":
                ids = illumina_probe_ids(gpl)
                if ids is not None:
                    ids.to_csv(os.path.join(out, "probe_ids.tsv.gz"), sep="\t", index=False)
    except Exception as e:
        print(f"{acc}: download failed ({e}), skipping")
        shutil.rmtree(out)
        continue

    # Processed values check Illumina column matching and stand in for unusable raw files
    matrix = f"{acc}-{gpl}" if len(set(s["gpl"] for s in samples.values())) > 1 else acc
    try:
        urllib.request.urlretrieve(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/matrix/{matrix}_series_matrix.txt.gz",
                                   os.path.join(out, "series_matrix.txt.gz"))
    except Exception as e:
        print(f"{acc}: no series matrix ({e})")
        if kind == "matrix":
            shutil.rmtree(out)
            # A series without a matrix won't get one; other failures are retried next run
            if getattr(e, "code", None) == 404:
                skip(acc, samples, raw_reason)
            continue

    platform = {"gse": acc, "gpl": gpl, "maker": maker, "n_samples": len(keep), "n_without_raw": len(samples) - len(with_raw)}
    if kind == "matrix":
        platform.update(n_without_raw=len(samples), reason=raw_reason)
    pd.DataFrame([platform]).to_csv(os.path.join(out, "platform.tsv"), sep="\t", index=False)
    print(f"{acc}: {len(keep)} {maker} samples from {gpl}")
