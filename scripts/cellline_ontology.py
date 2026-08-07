#!/usr/bin/env python
"""
Shared ontology helpers for the cell-line normalisation stages.

The text2term default mappers score against *every* branch of EFO (proteins,
diseases, assays, phenotypes ...), so a lexically perfect hit on the wrong kind
of entity (e.g. "PC9" -> PCSK9 protein at score 1.0) can out-rank the correct
cell class and be auto-accepted. This module restricts matching to the
cell-relevant branches and tags every term with its kind, so the normaliser can

  * match exact synonyms first (highest precision),
  * keep only cell-line / cell-type / tissue candidates,
  * hand the LLM a clean, kind-labelled candidate list.

It depends only on the standard library + the pickled cache text2term already
writes, so it imports cleanly in both the text2term and the LLM containers.
"""
import os
import re
import pickle
from functools import lru_cache

# CURIE / normalisation
_CURIE_RE = re.compile(r"[/#]([A-Za-z]+)_([0-9A-Za-z]+)$")


def iri_to_curie(iri: str) -> str:
    """http://purl.obolibrary.org/obo/CL_0000057 -> CL:0000057 ;
    http://www.ebi.ac.uk/efo/EFO_0002824 -> EFO:0002824 ;
    .../CVCL_S151 -> CVCL:S151 (Cellosaurus locals may contain letters)."""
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


# Descriptors that mean "this is a malignancy", used to stop a cancer phrase
# with no specifically-named line from being mapped onto a benign cell type.
MALIGNANT_RE = re.compile(
    r"cancer|tumou?r|carcinoma|sarcoma|glioma|glioblastoma|leukemi|leukaemi|"
    r"lymphoma|melanoma|adenocarcinoma|neoplas|blastoma|mesothelioma|"
    r"malignan|metasta", re.I)


def is_malignant(term: str) -> bool:
    return bool(MALIGNANT_RE.search(term or ""))


# Missing-value / non-informative annotations that must never resolve to a term.
# Cellosaurus contains real lines literally named "NA", "B", etc., so these
# common junk markers would otherwise mis-map to a random cell line.
NOISE_TERMS = {
    "na", "nan", "none", "null", "notapplicable", "notavailable", "unknown",
    "control", "ctrl", "normal", "wildtype", "wt", "untreated", "mock",
    "parental", "cell", "cells", "other", "mixed", "pooled", "empty", "blank",
}

# Below this normalised length an exact key is too ambiguous to trust (1-2 char
# Cellosaurus names/synonyms collide with common tokens like "B", "T", "NA").
MIN_EXACT_KEY_LEN = 3

# A short (<= 3 char) exact match that exists *only* in Cellosaurus is often an
# accession-name collision with a generic abbreviation (e.g. "CAF" = cancer-
# associated fibroblast vs the CVCL_R883 line, "HEK" vs HEK293). Don't auto-
# accept those -- route them to the LLM (seeded with the exact hit) so the GEO
# context decides. Curated EFO/CL labels of any length are still auto-accepted.
CVCL_MIN_AUTOACCEPT_LEN = 4


def is_noise(term: str) -> bool:
    return norm(term) in NOISE_TERMS


# Trailing noise words that are not part of the ontology label.
_SUFFIX_RE = re.compile(
    r"(?:\s+(?:cells?|cell\s+lines?|lines?|clones?|primary|cultures?))+\s*$", re.I)


def source_variants(term: str):
    """Ordered candidate strings to try for an exact-synonym lookup, most
    specific first. Covers the transforms text2term's fuzzy mappers miss:
    trailing 'cells/line', plural, and the NCI-H prefix abbreviation."""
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


# Ontology loading + kind classification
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

    # -- kind via prefix + transitive parent-label closure --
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

    # -- exact-synonym lookup with malignancy guard --
    def is_precise_for_malignant(self, curie, kind):
        """A malignant source phrase may only resolve to a specifically-named
        cell line -- not a benign cell type/tissue, and not a generic grouping
        node like 'ovarian cancer cell lines'."""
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


# IRI prefixes that isolate the cell-relevant obo branches for text2term's
# base_iris restriction. EFO_ is intentionally included but post-filtered by
# kind (its namespace also holds diseases/assays/phenotypes).
CELL_BASE_IRIS = (
    "http://purl.obolibrary.org/obo/CL_",
    "http://purl.obolibrary.org/obo/CLO_",
    "http://purl.obolibrary.org/obo/UBERON_",
    "http://purl.obolibrary.org/obo/BTO_",
    "http://purl.obolibrary.org/obo/CVCL_",
    "http://www.ebi.ac.uk/efo/EFO_",
)
