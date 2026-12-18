import argparse
import json
import os
import sys

import h5py
import numpy as np
import pandas as pd

# Same layout as the NCBI GEO counts (Entrez rows x GSM columns)

parser = argparse.ArgumentParser(description="Extract per-series counts from the ARCHS4 human gene h5")
parser.add_argument("--accessions", required=True, help="file with an 'accession' column")
parser.add_argument("--h5", required=True)
parser.add_argument("--ensembl_entrez", required=True, help="Ensembl's <species>.<release>.entrez.tsv.gz for the ARCHS4 release")
parser.add_argument("--genes", required=True, help="genes.json from the gene database, for Entrez symbols")
parser.add_argument("--cache_dir", default="", help="skip series already extracted here")
parser.add_argument("--max_singlecell", type=float, default=0.5)
args = parser.parse_args()

accessions = pd.read_csv(args.accessions, sep="\t", dtype=str)["accession"]
accessions = sorted(set(accessions[accessions.str.fullmatch(r"GSE\d+", na=False)]))

links = pd.read_csv(args.ensembl_entrez, sep="\t", dtype=str)
links = links[links["db_name"] == "EntrezGene"][["gene_stable_id", "xref"]].drop_duplicates()
entrez_symbol = {g["gene_id"]: g["symbol"] for g in json.load(open(args.genes))}

with h5py.File(args.h5, "r") as f:
    series = pd.Series(f["meta/samples/series_id"][:].astype(str)).str.split(",")
    gsms = f["meta/samples/geo_accession"][:].astype(str)
    singlecell = f["meta/samples/singlecellprobability"][:]
    genes = pd.DataFrame({"gene_stable_id": f["meta/genes/ensembl_gene"][:].astype(str),
                          "symbol": f["meta/genes/symbol"][:].astype(str)})

    # Where a gene links to several Entrez IDs keep the one whose symbol matches
    candidates = links.merge(genes, on="gene_stable_id")
    several = candidates["gene_stable_id"].duplicated(keep=False)
    chosen = candidates[~several | (candidates["xref"].map(entrez_symbol) == candidates["symbol"])]
    chosen = chosen[~chosen["gene_stable_id"].duplicated(keep=False)]
    entrez = genes["gene_stable_id"].map(chosen.set_index("gene_stable_id")["xref"]).values
    keep_genes = ~pd.isna(entrez)

    # The counts files carry only Entrez IDs, so record what became of each Ensembl gene
    mapping = genes.rename(columns={"gene_stable_id": "ensembl_gene"})
    mapping["linked_entrez"] = mapping["ensembl_gene"].map(
        links.groupby("gene_stable_id")["xref"].agg(lambda x: ",".join(sorted(x))))
    mapping["entrez"] = entrez
    mapping["entrez_symbol"] = mapping["entrez"].map(entrez_symbol)
    shared = mapping["entrez"].map(mapping["entrez"].value_counts()) > 1
    mapping["status"] = np.select(
        [shared, keep_genes, mapping["linked_entrez"].isna()],
        ["summed", "kept", "no_entrez_link"],
        default="no_unique_symbol_match",
    )
    mapping.to_csv("archs4_ensembl_entrez.tsv", sep="\t", index=False, na_rep="NA")
    print(f"{len(mapping)} ARCHS4 genes -> {mapping['entrez'].nunique()} Entrez IDs:",
          mapping["status"].value_counts().to_dict())

    for acc in accessions:
        out = f"{acc}_archs4_counts.tsv.gz"
        if args.cache_dir and os.path.exists(os.path.join(args.cache_dir, out)):
            print(f"{acc}: already in cache, skipping")
            continue

        idx = np.flatnonzero(series.map(lambda s: acc in s).values)
        if len(idx) == 0:
            print(f"{acc}: not in ARCHS4, skipping")
            continue

        # Kept, but flagged so the signature can be checked by hand
        for i in idx[singlecell[idx] > args.max_singlecell]:
            print(f"WARNING: {acc} {gsms[i]} singlecellprobability {singlecell[i]:.2f}", file=sys.stderr)

        # Ensembl genes sharing an Entrez ID (haplotype copies) are summed
        counts = pd.DataFrame(f["data/expression"][:, idx][keep_genes], columns=gsms[idx])
        counts = counts.groupby(entrez[keep_genes]).sum()
        counts.index.name = "GeneID"
        counts.to_csv(out, sep="\t")
        print(f"{acc}: {len(idx)} samples")
