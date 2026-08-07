import GEOparse
import pandas as pd
import time
import humanize
import os
import glob
import argparse
import shutil

# Fetch GSE metadata
def fetch_gse_metadata(gse_id):
    print(f"Fetching metadata for {gse_id}...")
    start_time = time.time()
    gse = GEOparse.get_GEO(geo=gse_id, destdir="./", silent=True)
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

        # 1. Already in the local output dir, skip entirely
        if os.path.exists(output_file):
            print(f"[skip] {accession} already in output dir")
            continue

        # 2. Present in the global cache, copy and skip download
        if args.cache_dir:
            cached_file = os.path.join(args.cache_dir, f"{accession}_metadata.tsv")
            if os.path.exists(cached_file):
                print(f"[cache] {accession} found in cache, copying from {cached_file}")
                shutil.copy2(cached_file, output_file)
                continue

        # 3. Not cached, fetch from GEO then populate the cache
        try:
            tsv_string = fetch_gse_metadata(accession)

            with open(output_file, "w") as f:
                f.write(tsv_string)
            print(f"[saved] {output_file}")

            # Write through to cache so future runs skip the download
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
