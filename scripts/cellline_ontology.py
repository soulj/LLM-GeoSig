#!/usr/bin/env python
"""
Ontology helpers for cell-line normalisation.

Restricts matching to cell-line, cell-type and tissue terms, since text2term otherwise
scores every EFO branch (e.g. "PC9" -> PCSK9 protein at 1.0).
"""
import os
import re
import pickle
from functools import lru_cache

# CURIE / normalisation
_CURIE_RE = re.compile(r"[/#]([A-Za-z]+)_([0-9A-Za-z]+)$")


def iri_to_curie(iri: str) -> str:
    """.../obo/CL_0000057 -> CL:0000057, .../CVCL_S151 -> CVCL:S151."""
    m = _CURIE_RE.search(iri or "")
    return f"{m.group(1)}:{m.group(2)}" if m else (iri or "")


def prefix_of(curie: str) -> str:
    return curie.split(":", 1)[0] if ":" in curie else ""


def norm(s) -> str:
    """Aggressive normalisation for lexical comparison: lower-case, drop every
    non-alphanumeric character (so 'HCT-116', 'HCT 116', 'HCT116' all collide)."""
    if not isinstance(s, str):
        return ""
    return re.sub(r"[^a-z0-9]", "", s.lower())


# Stops a cancer phrase with no named line mapping onto a benign cell type
MALIGNANT_RE = re.compile(
    r"cancer|tumou?r|carcinoma|sarcoma|glioma|glioblastoma|leukemi|leukaemi|"
    r"lymphoma|melanoma|adenocarcinoma|neoplas|blastoma|mesothelioma|"
    r"malignan|metasta", re.I)


def is_malignant(term: str) -> bool:
    return bool(MALIGNANT_RE.search(term or ""))


# Cellosaurus has lines named "NA", "B" etc., so these must never resolve
NOISE_TERMS = {
    "na", "nan", "none", "null", "notapplicable", "notavailable", "unknown",
    "control", "ctrl", "normal", "wildtype", "wt", "untreated", "mock",
    "parental", "cell", "cells", "other", "mixed", "pooled", "empty", "blank",
}

# Shorter exact keys collide with tokens like "B", "T", "NA"
MIN_EXACT_KEY_LEN = 3

# Short Cellosaurus-only matches often collide with abbreviations ("CAF"), so send them to the LLM
CVCL_MIN_AUTOACCEPT_LEN = 4


def is_noise(term: str) -> bool:
    return norm(term) in NOISE_TERMS


# Trailing noise words that are not part of the ontology label.
_SUFFIX_RE = re.compile(
    r"(?:\s+(?:cells?|cell\s+lines?|lines?|clones?|primary|cultures?))+\s*$", re.I)


def source_variants(term: str):
    """Candidate strings for an exact-synonym lookup, most specific first."""
    seen = []

    def add(x):
        x = (x or "").strip()
        if x and x not in seen:
            seen.append(x)

    add(term)
    stripped = _SUFFIX_RE.sub("", term).strip()
    add(stripped)
    for base in (term, stripped):
        if base.endswith("s"):
            add(base[:-1])                       # naive de-pluralise
        # H1299 -> NCI-H1299 (very common cell-line abbreviation)
        m = re.match(r"^H(\d{2,4}[A-Za-z]?)$", base.strip())
        if m:
            add(f"NCI-H{m.group(1)}")
    return seen


# Ontology loading and kind classification
def load_ontology(cache_folder: str, acronym: str):
    """Return the {iri: OntologyTerm} dict text2term pickles, or {} if absent."""
    path = os.path.join(cache_folder, acronym, f"{acronym}-term-details.pickle")
    if not os.path.exists(path):
        return {}
    with open(path, "rb") as fh:
        return pickle.load(fh)


CELL_LINE_KIND, CELL_TYPE_KIND, TISSUE_KIND, OTHER_KIND = (
    "cell_line", "cell_type", "tissue", "other")


class OntologyIndex:
    """Merged, kind-aware view over one or more cached ontologies."""

    def __init__(self):
        self.terms = {}                 # iri -> OntologyTerm (all loaded)
        self._kind_memo = {}
        self.exact = {}                 # norm(text) -> (curie, label, kind)
        self.id2label = {}
        self.id2kind = {}
        self.grouping = set()           # curies that are non-leaf grouping nodes

    def _ancestor_labels(self, iri, _depth=0, _seen=None):
        if _seen is None:
            _seen = set()
        if iri in _seen or _depth > 40:
            return
        _seen.add(iri)
        term = self.terms.get(iri)
        if term is None:
            return
        for piri, plabel in (getattr(term, "parents", None) or {}).items():
            if isinstance(plabel, str):
                yield plabel
            yield from self._ancestor_labels(piri, _depth + 1, _seen)

    def kind(self, iri):
        if iri in self._kind_memo:
            return self._kind_memo[iri]
        curie = iri_to_curie(iri)
        pref = prefix_of(curie)
        term = self.terms.get(iri)
        own = getattr(term, "label", "") if term else ""
        result = OTHER_KIND
        if pref == "CVCL":
            result = CELL_LINE_KIND
        else:
            labels = [own] + list(self._ancestor_labels(iri))
            if any("cell line" in (l or "").lower() for l in labels):
                result = CELL_LINE_KIND
            elif pref in ("CL", "CLO"):
                result = CELL_TYPE_KIND
            elif pref in ("UBERON", "BTO"):
                result = TISSUE_KIND
            elif pref == "EFO" and any(
                    (l or "").lower() in ("cell", "native cell") or
                    (l or "").lower().endswith(" cell") for l in labels):
                result = CELL_TYPE_KIND
        self._kind_memo[iri] = result
        return result

    def add_ontology(self, terms: dict):
        self.terms.update(terms)

    def build(self):
        """Populate the exact-synonym index over cell-relevant terms only.
        On a normalised-text collision, prefer cell_line > cell_type > tissue."""
        rank = {CELL_LINE_KIND: 3, CELL_TYPE_KIND: 2, TISSUE_KIND: 1}
        for iri, term in self.terms.items():
            k = self.kind(iri)
            if k == OTHER_KIND:
                continue
            if getattr(term, "deprecated", False):
                continue
            curie = iri_to_curie(iri)
            label = getattr(term, "label", "") or ""
            if not label or label.lower().startswith("obsolete"):
                continue
            self.id2label[curie] = label
            self.id2kind[curie] = k
            if getattr(term, "children", None):
                self.grouping.add(curie)
            names = [label] + [s for s in (getattr(term, "synonyms", None) or set())
                               if isinstance(s, str)]
            for n in names:
                key = norm(n)
                if len(key) < MIN_EXACT_KEY_LEN:
                    continue
                prev = self.exact.get(key)
                if prev is None or rank[k] > rank[prev[2]]:
                    self.exact[key] = (curie, label, k)
        return self

    @property
    def allowed_curies(self):
        return set(self.id2kind)

    def is_precise_for_malignant(self, curie, kind):
        """A malignant phrase may only resolve to a named, non-grouping cell line."""
        return kind == CELL_LINE_KIND and curie not in self.grouping

    def exact_lookup(self, term: str):
        """Return (curie, label, kind) for an exact (normalised) synonym match,
        or None. A malignant phrase is guarded to a specific named cell line."""
        if is_noise(term):
            return None
        malignant = is_malignant(term)
        for variant in source_variants(term):
            hit = self.exact.get(norm(variant))
            if hit and not (malignant and not self.is_precise_for_malignant(hit[0], hit[2])):
                return hit
        return None


def load_index(cache_folder: str, acronyms):
    """Build a merged OntologyIndex over the given cached acronyms (missing ones
    are skipped, so EFO-only still works if CVCL was never cached)."""
    idx = OntologyIndex()
    for ac in acronyms:
        terms = load_ontology(cache_folder, ac)
        if terms:
            idx.add_ontology(terms)
    return idx.build()


# EFO_ also holds diseases and assays, so its terms are filtered by kind afterwards
CELL_BASE_IRIS = (
    "http://purl.obolibrary.org/obo/CL_",
    "http://purl.obolibrary.org/obo/CLO_",
    "http://purl.obolibrary.org/obo/UBERON_",
    "http://purl.obolibrary.org/obo/BTO_",
    "http://purl.obolibrary.org/obo/CVCL_",
    "http://www.ebi.ac.uk/efo/EFO_",
)
