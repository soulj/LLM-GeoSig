#!/usr/bin/env python3
"""Output tokens per series for a RUN_MODELS results folder, and whether the model hit its cap.

A model that hits max_new_tokens has usually looped, and its groups for that series are
dropped by the consensus. The count comes from inference_timings*.txt when the run wrote
one. Older runs did not, so their saved raw text is tokenised again with the model's own
tokeniser. With --check, series that have a recorded count are tokenised as well, to show
how close the two counts are.

Reads a results folder, or a .tar.gz or .zip holding one or more, without unpacking it.

Usage:
  count_output_tokens.py --input <dir|tar.gz|zip> --model qwen30b=<tokeniser dir> \
      --model magistral=<tokeniser dir> --dataset <name> --out <tsv> [--cap 12000] [--check]
"""
import argparse
import csv
import io
import os
import re
import tarfile
import zipfile

# Removing the special tokens before saving can shorten the text by a token or two
CAP_MARGIN = 5


def model_key(path):
    name = os.path.basename(path)
    if "Magistral" in name:
        return "magistral"
    if "Qwen3-30B" in name:
        return "qwen30b"
    return None


def members(source):
    """Yield (path, bytes) for every file in a folder, tar.gz or zip."""
    if os.path.isdir(source):
        for root, _, files in os.walk(source):
            for f in files:
                p = os.path.join(root, f)
                with open(p, "rb") as fh:
                    yield p, fh.read()
    elif source.endswith(".zip"):
        with zipfile.ZipFile(source) as z:
            for info in z.infolist():
                if not info.is_dir():
                    yield info.filename, z.read(info)
    else:
        with tarfile.open(source, "r|*") as t:
            for m in t:
                if m.isfile():
                    yield m.name, t.extractfile(m).read()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--model", action="append", required=True, help="key=tokeniser dir")
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cap", type=int, default=12000)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()

    from transformers import AutoTokenizer
    tokenisers = {}
    for spec in args.model:
        key, path = spec.split("=", 1)
        kw = {"fix_mistral_regex": True} if key == "magistral" else {}
        tokenisers[key] = AutoTokenizer.from_pretrained(path, **kw)

    recorded, raw = {}, {}
    for path, data in members(args.input):
        key = model_key(path) or model_key(os.path.dirname(path))
        if key is None or key not in tokenisers:
            continue
        name = os.path.basename(path)
        if re.match(r"inference_timings.*\.txt$", name):
            for row in csv.DictReader(io.StringIO(data.decode()), delimiter="\t"):
                recorded[(key, row["accession"])] = int(row["output_tokens"])
        elif name.endswith("_raw.txt"):
            raw[(key, name.split("_")[0])] = data.decode("utf-8", errors="replace")

    def tokens(key, text):
        return len(tokenisers[key](text, add_special_tokens=False)["input_ids"])

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["dataset", "model", "accession", "output_tokens", "count_from",
                    "retokenised", "hit_cap"])
        for key, acc in sorted(set(raw) | set(recorded)):
            text = raw.get((key, acc))
            if (key, acc) in recorded:
                n, source = recorded[(key, acc)], "inference_timings"
                again = tokens(key, text) if args.check and text is not None else ""
                hit = n >= args.cap
            else:
                n = again = tokens(key, text)
                source = "retokenised"
                hit = n >= args.cap - CAP_MARGIN
            w.writerow([args.dataset, key, acc, n, source, again, int(hit)])
    print(f"{args.dataset}: {len(set(raw) | set(recorded))} model-series, "
          f"{len(recorded)} with a recorded count, {len(raw)} raw texts")


if __name__ == "__main__":
    main()
