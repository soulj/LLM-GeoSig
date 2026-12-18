import argparse
import functools
import http.client
import io
import json
import urllib.request

import pandas as pd

# Probe -> Ensembl -> Entrez for each chip from Ensembl BioMart, else the GEO platform table.

parser = argparse.ArgumentParser(description="Build array probe to Entrez maps from Ensembl BioMart dumps")
parser.add_argument("--chips", required=True, help="assets/array_chips.tsv")
parser.add_argument("--mart_url", required=True, help="Ensembl mart dump folder, e.g. .../release-107/mysql/ensembl_mart_107")
parser.add_argument("--ensembl_entrez", required=True, help="Ensembl's <species>.<release>.entrez.tsv.gz")
parser.add_argument("--genes", required=True, help="genes.json from the gene database, for Entrez symbols")
parser.add_argument("--out", required=True)
args = parser.parse_args()

def mart_table(name, usecols):
    path = f"{name}.txt.gz"
    urllib.request.urlretrieve(f"{args.mart_url}/hsapiens_gene_ensembl__{path}", path)
    return pd.read_csv(path, sep="\t", header=None, usecols=list(usecols), names=list(usecols.values()),
                       dtype=str, na_values="\\N", quoting=3)

# Column positions come from the CREATE TABLE statements in ensembl_mart_<release>.sql.gz
transcripts = mart_table("transcript__main", {12: "ensembl_gene", 14: "symbol", 38: "transcript"})

# Same Ensembl -> Entrez rule as extract_archs4_counts.py
links = pd.read_csv(args.ensembl_entrez, sep="\t", dtype=str)
links = links[links["db_name"] == "EntrezGene"][["gene_stable_id", "xref"]].drop_duplicates()
entrez_symbol = {g["gene_id"]: g["symbol"] for g in json.load(open(args.genes))}
symbols = pd.Series(entrez_symbol)
symbol_entrez = symbols[~symbols.duplicated(keep=False)].reset_index().set_index(0)["index"]
genes = transcripts[["ensembl_gene", "symbol"]].drop_duplicates("ensembl_gene")
links = links.merge(genes, left_on="gene_stable_id", right_on="ensembl_gene")
several = links["gene_stable_id"].duplicated(keep=False)
links = links[~several | (links["xref"].map(entrez_symbol) == links["symbol"])]
links = links[~links["gene_stable_id"].duplicated(keep=False)]
gene_entrez = links.set_index("gene_stable_id")["xref"]

@functools.cache
def ensembl_probes(array):
    dm = mart_table(f"efg_{array}__dm", {1: "transcript", 2: "probe"}).dropna()
    dm = dm.merge(transcripts[["transcript", "ensembl_gene"]], on="transcript").drop_duplicates(["probe", "ensembl_gene"])
    dm["entrez"] = dm["ensembl_gene"].map(gene_entrez)
    # Count by Entrez ID, as alternative haplotype copies have their own Ensembl IDs
    probes = dm.groupby("probe").agg(ensembl_gene=("ensembl_gene", lambda g: ",".join(sorted(g))),
                                     entrez=("entrez", lambda e: ",".join(sorted(set(e.dropna()))))).reset_index()
    probes["status"] = "mapped"
    probes.loc[probes["entrez"] == "", "status"] = "no entrez"
    probes.loc[probes["entrez"].str.contains(","), "status"] = "several genes"
    probes["source"] = f"Ensembl 107 {array}"
    return probes


@functools.cache
def platform_entrez(gpl):
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl}&targ=self&form=text&view=full"
    # GEO sometimes returns a page without the table or drops the connection, so try a few times
    for attempt in range(3):
        try:
            text = urllib.request.urlopen(url, timeout=1200).read().decode("utf-8", "replace")
        except (http.client.IncompleteRead, OSError) as e:
            print(f"{gpl}: download failed ({e}), retrying")
            continue
        if "!platform_table_begin" in text:
            break
    else:
        raise RuntimeError(f"{gpl}: GEO returned no platform table")
    # GEO uses \r\n line ends, which pandas handles
    table = text.split("!platform_table_begin")[1].split("!platform_table_end")[0]
    table = pd.read_csv(io.StringIO(table), sep="\t", dtype=str, quoting=3)
    col = next((c for c in ["ENTREZ_GENE_ID", "Entrez_Gene_ID", "Entrez Gene", "GENE", "LOCUSLINK_ID", "gene_assignment",
                            "Entrez GeneID", "EntrezGeneID", "GeneID", "Gene_ID", "Entrez_gene", "Entrez gene",
                            "Entrez_GeneID", "ENTREZ_ID", "GENE_ID"] if c in table), None)
    # Some platforms name genes by symbol only, so take those that are one gene's current symbol
    symbol_col = next((c for c in ["Symbol", "SYMBOL", "GENE_SYMBOL", "Gene Symbol", "Gene_symbol", "Gene_Symbol",
                                   "gene_symbol", "symbol", "GENE SYMBOL", "Gene_Symbols", "ORF"] if c in table), None)
    if col is None and symbol_col is None:
        raise RuntimeError(f"{gpl}: no Entrez or symbol column in the platform table")
    if col is None:
        entrez = table[symbol_col].map(symbol_entrez).fillna("")
    else:
        entrez = table[col].fillna("")
    if col == "gene_assignment":
        # "accession // symbol // name // cytoband // Entrez /// ..." for each transcript
        entrez = entrez.str.split(" /// ").map(lambda t: ",".join(sorted({x.split(" // ")[4] for x in t if x.count(" // ") >= 4})))
    # Several IDs, retired IDs and "---" are all left out
    keep = entrez.isin(entrez_symbol)
    return pd.Series(entrez[keep].values, index=table["ID"][keep].values)


maps = []
for chip in pd.read_csv(args.chips, sep="\t", dtype=str).dropna(subset=["ensembl_array", "gpl"], how="all").itertuples():
    # Custom Agilent designs reuse catalogue probes, so take the union of maps, first listed wins
    if isinstance(chip.ensembl_array, str):
        probes = pd.concat([ensembl_probes(a) for a in chip.ensembl_array.split(",")]).drop_duplicates("probe")
    else:
        probes = pd.DataFrame(columns=["probe", "ensembl_gene", "entrez", "status", "source"])
    if isinstance(chip.gpl, str):
        extra = platform_entrez(chip.gpl)
        extra = extra[~extra.index.isin(probes["probe"])]
        probes = pd.concat([probes, pd.DataFrame({"probe": extra.index, "ensembl_gene": "", "entrez": extra.values,
                                                  "status": "mapped", "source": f"{chip.gpl} annotation"})])
    probes.insert(0, "chip", chip.chip)
    print(f"{chip.chip}: {len(probes)} probes, {(probes['status'] == 'mapped').sum()} mapped to one Entrez gene, "
          f"{probes['source'].str.endswith('annotation').sum()} of them from the platform annotation")
    maps.append(probes)

pd.concat(maps).to_csv(args.out, sep="\t", index=False)
