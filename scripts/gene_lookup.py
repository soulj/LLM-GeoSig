"""
Gene database lookups and circRNA, miRNA and ID rules for normalise_genes.py, usable without a GPU.

Reference files, downloaded by DOWNLOAD_TARGET_REFS:
    hgnc_complete_set.txt   HGNC IDs, Entrez IDs, locus types, miRBase links
    hsa.gff3                miRBase mature miRNAs and the precursors they come from
    hsa_hg19_circRNA.txt    circBase IDs and host genes
    human_bed_v3.0.txt      circAtlas 3.0 IDs (optional, no stable download URL)
"""
import csv
import pickle
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional

from rapidfuzz import process, fuzz

# HGNC locus types as Ensembl-style biotypes, to match the curated truth
BIOTYPES = {
    "gene with protein product": "protein_coding",
    "RNA, long non-coding": "lncRNA",
    "RNA, micro": "miRNA",
    "RNA, small nuclear": "snRNA",
    "RNA, small nucleolar": "snoRNA",
    "RNA, transfer": "tRNA",
    "RNA, ribosomal": "rRNA",
    "RNA, vault": "vault_RNA",
    "RNA, Y": "Y_RNA",
    "RNA, misc": "misc_RNA",
    "RNA, cluster": "RNA_cluster",
    "pseudogene": "pseudogene",
    "immunoglobulin gene": "IG_gene",
    "immunoglobulin pseudogene": "IG_pseudogene",
    "T cell receptor gene": "TR_gene",
    "T cell receptor pseudogene": "TR_pseudogene",
}

CIRC = re.compile(r"^(hsa[_-])?circ", re.IGNORECASE)
# After "circ": a 7-digit circBase number or a host gene with optional isoform
CIRC_BODY = re.compile(r"^(?:rna(?=[_\-\d]))?[_-]?(.*)$", re.IGNORECASE)

# miR-340-5p, miRNA-146a, MIR16, let-7a. The end anchor excludes host genes like MIR17HG.
MIRNA = re.compile(
    r"^(?:hsa[-_]?)?(?:(?:mir|mirna|microrna)|(let))[-_ ]?(\d+[a-z]?)"
    r"(?:[-_](\d+))?(?:[-_ ]?([35]p))?$",
    re.IGNORECASE,
)

ID_PATTERNS = [
    (re.compile(r"^LOC(\d+)$", re.IGNORECASE), lambda m: f"NCBIGene:{m.group(1)}"),
    (re.compile(r"^CATG\d+(\.\d+)?$", re.IGNORECASE), lambda m: f"FANTOM_CAT:{m.group(0).upper()}"),
    (re.compile(r"^ENS[GT]\d+(\.\d+)?$", re.IGNORECASE), lambda m: f"Ensembl:{m.group(0).upper()}"),
]


def natural_key(s: str):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


class OfflineGeneDB:
    def __init__(self, db_path: str):
        db_path = Path(db_path)
        print("Loading gene database...")
        with open(db_path / "genes.pkl", "rb") as f:
            self.genes = pickle.load(f)
        with open(db_path / "symbol_lookup.pkl", "rb") as f:
            self.symbol_lookup = pickle.load(f)

        # An alias can belong to several genes, so keep them all
        self.synonym_map = defaultdict(list)
        for gene in self.genes:
            for syn in gene.get("synonyms", []):
                if syn:
                    self.synonym_map[syn].append(gene)
        self.synonyms = list(self.synonym_map)
        # Aliases are written in any case (HUR for HuR), so match on lower case
        self.synonyms_lower = [syn.lower() for syn in self.synonyms]
        print(f"Loaded {len(self.genes)} genes with {len(self.symbol_lookup)} symbols and {len(self.synonym_map)} synonyms")

    def direct_lookup(self, symbol: str) -> Optional[Dict]:
        return self.symbol_lookup.get(symbol.upper())

    def fuzzy_lookup(self, query: str, limit: int = 5, score_cutoff: int = 70) -> List[Dict]:
        # Look past top_k as one gene can match through several synonyms
        matches = process.extract(query.lower(), self.synonyms_lower, scorer=fuzz.token_set_ratio,
                                  limit=limit * 10, score_cutoff=score_cutoff)
        results = []
        seen = set()
        for _, score, index in matches:
            match = self.synonyms[index]
            for gene in self.synonym_map[match]:
                if gene["gene_id"] in seen:
                    continue
                seen.add(gene["gene_id"])
                gene = gene.copy()
                gene["match_type"] = "fuzzy_synonym"
                gene["matched_synonym"] = match
                results.append(gene)
                if len(results) == limit:
                    return results
        return results

    def search(self, query: str, top_k: int = 5) -> List[Dict]:
        gene = self.direct_lookup(query)
        if gene:
            gene = gene.copy()
            gene["match_type"] = "exact_symbol"
            return [gene]
        return self.fuzzy_lookup(query, limit=top_k)


# Names HGNC can't settle, mapped to the gene they almost always mean in a perturbation
KNOWN_NAMES = {
    "A20": "TNFAIP3", "AEP": "LGMN", "ANCR": "DANCR", "COX2": "PTGS2", "CPT1": "CPT1A", "CSB": "ERCC6", "DMT1": "SLC11A2",
    "E6AP UBE3A": "UBE3A", "FOXA1 (VALID HGNC SYMBOL)": "FOXA1", "GLP": "EHMT1",
    "HNRNPC1": "HNRNPC", "HNRNPC2": "HNRNPC", "HP1G": "CBX3", "KLOTHO": "KL",
    "MCT4": "SLC16A3", "METL4": "METTL4", "MTTL14": "METTL14", "MTTL16": "METTL16",
    "NRF2": "NFE2L2", "OCT4A": "POU5F1", "ONE CUT2": "ONECUT2", "P50": "NFKB1",
    "PC4": "SUB1", "PHOSPH1": "PHOSPHO1", "PRL3": "PTP4A3", "SCL": "TAL1",
    "SRC1": "NCOA1", "TGFBRIII": "TGFBR3", "USP2A": "USP2", "YWHZ": "YWHAZ",
}
# Names the series text has to decide: (pattern, gene if it matches, gene otherwise)
CONTEXT_NAMES = {
    "TAZ": (re.compile(r"tafazzin|barth", re.I), "TAFAZZIN", "WWTR1"),
    "TCF1": (re.compile(r"HNF-?1|hepat|liver", re.I), "HNF1A", "TCF7"),
}
# Names that fuzzy or alias matching would turn into an unrelated gene (EBNA1 -> THRA)
NOT_ONE_HUMAN_GENE = {
    "A29L", "A35R", "ALU", "BGLF5", "BLRF2", "BNRF1", "BRCA", "CAS9", "CHM1", "CTCL", "E4ORF3", "EBNA1",
    "ERVK", "ERVK1", "ERVK11", "GFP", "HBV", "HBX", "HERVH", "HERVH1", "HERVH2", "HERVH3",
    "HIV1_TAT", "I1L", "ICP0", "L1", "L1 RETROTRANSPOSON", "L1HS", "L1MC1", "L1ORF1", "L1RP",
    "LINE1", "LMP1", "LMP2A", "LTR2B", "LTR5HS", "MIRNA", "MLL4", "MLT2A1", "MTORC1", "NAIL", "NEF",
    "NSP1", "NSP12", "NSP13", "NSP2", "ORF-K13", "ORF-K3", "ORF1P", "ORF57", "ORF8", "ORF9B",
    "ORF9C", "PARROT", "RAS", "RDRP", "REC", "S", "SREBP", "SRFJ", "TET", "U1", "U2", "VP55",
}


class TargetRules:
    def __init__(self, ref_dir: str):
        ref_dir = Path(ref_dir)
        self._load_hgnc(ref_dir / "hgnc_complete_set.txt")
        self._load_mirbase(ref_dir / "hsa.gff3")
        self._load_circbase(ref_dir / "hsa_hg19_circRNA.txt")
        self._load_circatlas(ref_dir / "human_bed_v3.0.txt")

    def _load_hgnc(self, path):
        self.hgnc = {}
        self.hgnc_upper = {}
        self.hgnc_by_entrez = {}
        self.mirbase_to_symbol = {}
        previous = defaultdict(set)
        alias = defaultdict(set)
        with open(path, encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                symbol = row["symbol"]
                self.hgnc[symbol] = row
                self.hgnc_upper[symbol.upper()] = symbol
                if row["entrez_id"]:
                    self.hgnc_by_entrez[row["entrez_id"]] = row
                for acc in self._split(row.get("mirbase", "")):
                    self.mirbase_to_symbol[acc] = symbol
                for s in self._split(row.get("prev_symbol", "")):
                    previous[s.upper()].add(symbol)
                for s in self._split(row.get("alias_symbol", "")):
                    alias[s.upper()].add(symbol)
        # Only names that point to a single approved symbol are usable
        self.hgnc_previous = {k: next(iter(v)) for k, v in previous.items() if len(v) == 1}
        self.hgnc_alias = {k: next(iter(v)) for k, v in alias.items() if len(v) == 1}

    @staticmethod
    def _split(field: str) -> List[str]:
        return [s for s in field.strip('"').split("|") if s]

    def _load_mirbase(self, path):
        self.precursors = {}
        self.mature_to_precursors = defaultdict(set)
        with open(path, encoding="utf-8") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 9:
                    continue
                attrs = dict(a.split("=", 1) for a in cols[8].split(";") if "=" in a)
                if cols[2] == "miRNA_primary_transcript":
                    self.precursors[attrs["Name"].lower()] = attrs["ID"]
                elif cols[2] == "miRNA":
                    self.mature_to_precursors[attrs["Name"].lower()].add(attrs["Derives_from"])

    def _load_circbase(self, path):
        self.circbase = {}
        with open(path, encoding="utf-8") as f:
            for row in csv.reader(f, delimiter="\t"):
                if row[0].startswith("#"):
                    continue
                self.circbase[row[4]] = row[11]

    def _load_circatlas(self, path):
        self.circatlas = set()
        if not path.exists():
            print(f"No {path.name}, so circAtlas-style names only get a host gene")
            return
        with open(path, encoding="utf-8") as f:
            next(f)
            self.circatlas = {line.rstrip("\n").split("\t")[4] for line in f}

    def approved_symbol(self, name: str) -> Optional[str]:
        key = name.upper()
        return self.hgnc_upper.get(key) or self.hgnc_previous.get(key) or self.hgnc_alias.get(key)

    def annotate(self, symbol: str, ncbi_gene_id: Optional[str] = None) -> Dict:
        """target_id, entrez_id and biotype for a symbol, from HGNC as in the curated truth."""
        # The gene database can lag HGNC renames, so fall back to Entrez ID then previous symbols
        row = (self.hgnc.get(symbol)
               or self.hgnc_by_entrez.get(ncbi_gene_id or "")
               or self.hgnc.get(self.hgnc_previous.get(symbol.upper(), "")))
        if row:
            locus = row["locus_type"]
            return {
                "target_id": row["hgnc_id"],
                "entrez_id": row["entrez_id"] or ncbi_gene_id or "",
                "biotype": BIOTYPES.get(locus, locus.replace(", ", "_").replace(" ", "_")),
            }
        if ncbi_gene_id:
            return {"target_id": f"NCBIGene:{ncbi_gene_id}", "entrez_id": ncbi_gene_id, "biotype": ""}
        return {"target_id": "", "entrez_id": "", "biotype": ""}

    def known_name(self, name: str, text: str = "") -> Optional[Dict]:
        """A fixed answer for names in the tables above; text is the series description."""
        key = name.upper()
        if key in NOT_ONE_HUMAN_GENE:
            return {"normalized_gene": name, "method": "unmatched", "reasoning": "Not one human gene",
                    "target_id": "", "entrez_id": "", "biotype": "", "host_gene": ""}
        symbol = KNOWN_NAMES.get(key)
        if key in CONTEXT_NAMES:
            pattern, if_match, otherwise = CONTEXT_NAMES[key]
            symbol = if_match if pattern.search(text) else otherwise
        if symbol:
            return {"normalized_gene": symbol, "method": "known_name", "reasoning": "Common name table",
                    "host_gene": "", **self.annotate(symbol)}
        return None

    def approved_name(self, name: str) -> Optional[Dict]:
        """A name that is itself an approved HGNC symbol, whatever its case."""
        symbol = self.hgnc_upper.get(name.upper())
        if symbol:
            return {"normalized_gene": symbol, "method": "hgnc_symbol", "reasoning": "Approved HGNC symbol",
                    "host_gene": "", **self.annotate(symbol)}
        return None

    def unique_alias(self, name: str) -> Optional[Dict]:
        """A previous symbol or alias that HGNC gives to one gene only. Only for names
        nothing else resolved: HGNC's owner can be the wrong gene (YAP -> YY1AP1)."""
        symbol = self.approved_symbol(name)
        if symbol:
            return {"normalized_gene": symbol, "method": "hgnc_alias", "reasoning": "Unique HGNC alias",
                    "host_gene": "", **self.annotate(symbol)}
        return None

    def circrna(self, name: str) -> Optional[Dict]:
        """circRNAs are never mapped to a gene. The host goes in host_gene."""
        result = {"normalized_gene": name, "method": "circrna", "biotype": "circRNA",
                  "target_id": "", "entrez_id": "", "host_gene": ""}
        if name in self.circatlas:
            result.update(target_id=f"circAtlas:{name}", reasoning="circAtlas ID",
                          host_gene=self.approved_symbol(name[4:name.rindex("_")]) or "")
            return result
        m = CIRC.match(name)
        if not m:
            return None
        result["normalized_gene"] = (m.group(1) or "").lower() + "circ" + name[m.end():]
        body = CIRC_BODY.match(name[m.end():]).group(1)

        # Any circBase number is a valid ID, but only those in the download have a host
        if re.fullmatch(r"\d{7}", body):
            circ_id = f"hsa_circ_{body}"
            host = self.circbase.get(circ_id)
            result["target_id"] = f"circBase:{circ_id}"
            result["host_gene"] = (self.approved_symbol(host) or host) if host else ""
            result["reasoning"] = "circBase ID" if host else "circBase ID with no host in the circBase table"
            return result

        # A host gene only gets an ID with an isoform naming a circAtlas entry
        numbered = re.fullmatch(r"(.+?)[_-](\d+)", body)
        host = numbered.group(1) if numbered else body
        approved = self.approved_symbol(host) if host and not host.isdigit() else None
        result["host_gene"] = approved or ""
        if approved and numbered:
            atlas_id = f"hsa-{approved}_{int(numbered.group(2)):04d}"
            if atlas_id in self.circatlas:
                result.update(target_id=f"circAtlas:{atlas_id}", reasoning="circAtlas ID")
                return result
        result["reasoning"] = (f"circRNA from {approved}; no circRNA ID in the name" if approved
                               else "circRNA with no circRNA ID or known host gene")
        return result

    def mirna(self, name: str) -> Optional[Dict]:
        """Mature or precursor miRNA names go to the HGNC MIR gene of the precursor."""
        m = MIRNA.match(name)
        if not m:
            return None
        family = "let" if m.group(1) else "mir"
        number, locus, arm = m.group(2).lower(), m.group(3), m.group(4)
        base = f"hsa-{family}-{number}"

        precursors = set()
        if locus and f"{base}-{locus}" in self.precursors:
            precursors.add(self.precursors[f"{base}-{locus}"])
        if not precursors:
            # Papers mix up miR and mir, so key on lower case
            tries = [f"{base}-{arm.lower()}", base] if arm else [base, f"{base}-5p", f"{base}-3p"]
            for t in tries:
                precursors |= self.mature_to_precursors.get(t, set())
        if not precursors:
            precursors = {acc for pname, acc in self.precursors.items()
                          if pname == base or re.fullmatch(re.escape(base) + r"-\d+", pname)}

        symbols = sorted({self.mirbase_to_symbol[p] for p in precursors if p in self.mirbase_to_symbol},
                         key=natural_key)
        if not symbols:
            return None
        symbol = symbols[0]
        if len(symbols) > 1:
            method = "mirna_multilocus"
            reasoning = f"Made by {', '.join(symbols)}; took the first"
        else:
            method = "mirna"
            reasoning = "miRBase precursor"
        return {"normalized_gene": symbol, "method": method, "reasoning": reasoning,
                "host_gene": "", **self.annotate(symbol)}

    def id_pattern(self, name: str) -> Optional[Dict]:
        for pattern, make_id in ID_PATTERNS:
            m = pattern.match(name)
            if m:
                target_id = make_id(m)
                return {"normalized_gene": name, "method": "id_pattern",
                        "reasoning": "Database ID", "target_id": target_id,
                        "entrez_id": target_id.split(":")[1] if target_id.startswith("NCBIGene:") else "",
                        "biotype": "", "host_gene": ""}
        return None
