import GEOparse
import gzip
import pandas as pd
import time
import humanize
import os
import glob
import argparse
import shutil
import signal

# GEOparse sets no request timeout, so an alarm stops a stalled transfer
FETCH_TIMEOUT_S = 600

def _fetch_timed_out(signum, frame):
    raise TimeoutError(f"GEO fetch exceeded {FETCH_TIMEOUT_S}s")

signal.signal(signal.SIGALRM, _fetch_timed_out)

# Strip the data tables before parsing, as large series exhaust memory
def strip_soft_tables(src, dest):
    in_table = False
    with gzip.open(src, "rt", errors="replace") as fin, open(dest, "w") as fout:
        for line in fin:
            if in_table:
                if line.startswith("!") and "_table_end" in line:
                    in_table = False
            elif line.startswith("!") and "_table_begin" in line:
                in_table = True
            elif not line.startswith("#"):
                fout.write(line)

# Fetch GSE metadata
def fetch_gse_metadata(gse_id):
    print(f"Fetching metadata for {gse_id}...")
    start_time = time.time()
    soft_gz, _ = GEOparse.get_GEO_file(gse_id, destdir="./", silent=True)
    soft = f"{gse_id}_family.notables.soft"
    strip_soft_tables(soft_gz, soft)
    gse = GEOparse.get_GEO(filepath=soft, geotype="GSE", silent=True)
    duration = time.time() - start_time
    print(f"Metadata fetched in {humanize.precisedelta(duration)}")

    gse_title = gse.metadata.get("title", [""])[0]
    gse_summary = gse.metadata.get("summary", [""])[0]
    overall_design = gse.metadata.get("overall_design", [""])[0]

    table_lines = [
        f"# title: {gse_title}",
        f"# summary: {gse_summary}",
        f"# design: {overall_design}",
        "GSM\ttitle\tdescription\tsource\tcharacteristics\torganism\tmolecule\tlibrary_strategy\tlibrary_source\tlibrary_selection"
    ]

    for gsm_name, gsm in gse.gsms.items():
        title = gsm.metadata.get("title", [""])[0]
        desc = gsm.metadata.get("description", [""])[0]
        source = gsm.metadata.get("source_name_ch1", [""])[0]
        organism = gsm.metadata.get("organism_ch1", [""])[0]
        characteristics = gsm.metadata.get("characteristics_ch1", [""])
        characteristics_str = "; ".join(characteristics)
        molecule = gsm.metadata.get("molecule_ch1", [""])[0]
        lib_strategy = gsm.metadata.get("library_strategy", [""])[0]
        lib_source = gsm.metadata.get("library_source", [""])[0]
        lib_selection = gsm.metadata.get("library_selection", [""])[0]
        table_lines.append(
            f"{gsm_name}\t{title}\t{desc}\t{source}\t{characteristics_str}\t{organism}\t{molecule}\t{lib_strategy}\t{lib_source}\t{lib_selection}"
        )

    return "\n".join(table_lines)

# Main script
def main():
    parser = argparse.ArgumentParser(description="Fetch GEO metadata for a list of GSE accession numbers.")
    parser.add_argument("--input",      required=True,  help="TSV with an 'accession' column.")
    parser.add_argument("--output",     required=True,  help="Output directory for metadata TSV files.")
    parser.add_argument("--cache_dir",  default=None,   help="Global cache directory to check before downloading.")
    args = parser.parse_args()

    os.makedirs(args.output, exist_ok=True)

    df = pd.read_csv(args.input, sep="\t")
    if "accession" not in df.columns:
        raise ValueError("Input file must contain a column named 'accession'.")

    for accession in df["accession"].drop_duplicates():
        output_file = os.path.join(args.output, f"{accession}_metadata.tsv")

        if os.path.exists(output_file):
            print(f"[skip] {accession} already in output dir")
            continue

        if args.cache_dir:
            cached_file = os.path.join(args.cache_dir, f"{accession}_metadata.tsv")
            if os.path.exists(cached_file):
                print(f"[cache] {accession} found in cache, copying from {cached_file}")
                shutil.copy2(cached_file, output_file)
                continue

        try:
            signal.alarm(FETCH_TIMEOUT_S)
            try:
                tsv_string = fetch_gse_metadata(accession)
            finally:
                signal.alarm(0)

            with open(output_file, "w") as f:
                f.write(tsv_string)
            print(f"[saved] {output_file}")

            if args.cache_dir:
                os.makedirs(args.cache_dir, exist_ok=True)
                cached_file = os.path.join(args.cache_dir, f"{accession}_metadata.tsv")
                shutil.copy2(output_file, cached_file)
                print(f"[cache] written to {cached_file}")

        except Exception as e:
            print(f"[error] Failed to process {accession}: {e}")

        finally:
            for f in glob.glob(f"{accession}*soft*"):
                try:
                    os.remove(f)
                    print(f"[cleanup] removed {f}")
                except Exception as e:
                    print(f"[warning] could not remove {f}: {e}")

if __name__ == "__main__":
    main()
