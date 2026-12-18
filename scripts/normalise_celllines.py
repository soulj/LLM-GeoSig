#!/usr/bin/env python
"""
Normalise free-text `cell_line` values to EFO/Cellosaurus IDs with text2term.

Exact synonyms are tried first, then the fuzzy mapper. Weak matches are left
"pending_llm" for confirm_celllines.py. Adds these columns:
    cell_line_efo_id      - ontology CURIE (e.g. EFO:0001086, CVCL_1560, CL:0000084)
    cell_line_efo_label   - the matched ontology term label
    cell_line_efo_kind    - cell_line | cell_type | tissue (blank if unmapped)
    cell_line_map_score   - mapping confidence in [0, 1]
    cell_line_map_method  - text2term_exact | text2term_<mapper> | pending_llm | unmapped
"""
import argparse
import glob
import sys
from pathlib import Path

import pandas as pd
import text2term

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cellline_ontology as co
from checkpoint import Checkpoint

CANDIDATES_FILE = "_cellline_candidates.json"
LOG_FILE = "cellline_normalization_log.tsv"
TERMS_STATE = "_stage1_terms.json"


def _build_mapper_lookup():
    lookup = {}
    for cli_name, attr in [
        ("tfidf", "TFIDF"), ("levenshtein", "LEVENSHTEIN"),
        ("jaro_winkler", "JARO_WINKLER"), ("jaccard", "JACCARD"),
        ("fuzzy", "FUZZY"), ("zooma", "ZOOMA"), ("bioportal", "BIOPORTAL"),
    ]:
        if hasattr(text2term.Mapper, attr):
            lookup[cli_name] = getattr(text2term.Mapper, attr)
    return lookup


MAPPERS = _build_mapper_lookup()


def parse_args():
    p = argparse.ArgumentParser(description="Normalise cell lines/tissues to EFO IDs with text2term.")
    p.add_argument("-i", "--input-dir", required=True,
                   help="Directory of gene-normalised *.tsv files")
    p.add_argument("-o", "--output-dir", required=True)
    p.add_argument("--column", default="cell_line",
                   help="Column holding the free-text cell line / tissue")
    p.add_argument("--ontologies", default="EFO,CVCL",
                   help="Comma-separated cached ontology acronyms to match against "
                        "(missing ones are skipped)")
    p.add_argument("--min-score", type=float, default=0.8,
                   help="Score at/above which a fuzzy mapping is auto-accepted [0-1]")
    p.add_argument("--candidate-floor", type=float, default=0.3,
                   help="Minimum score for a candidate to be offered to the LLM stage")
    p.add_argument("--candidate-topk", type=int, default=5,
                   help="How many EFO candidates to keep for the LLM stage")
    p.add_argument("--mapper", default="tfidf", choices=sorted(MAPPERS.keys()))
    p.add_argument("--term-type", default="class", choices=["class", "property", "any"])
    p.add_argument("--use-cache", default="yes", choices=["yes", "no"])
    p.add_argument("--cache-folder", default=".cache",
                   help="Folder holding the cached ontologies (see build_efo_cache.py)")
    p.add_argument("--checkpoint-dir", default="",
                   help="Persistent dir for incremental output + restart state. "
                        "Finished TSVs appear there as they are written and are "
                        "reused on a re-run; empty disables checkpointing.")
    return p.parse_args()


def _col(df, name):
    """Case-insensitive column accessor (text2term column casing varies by version)."""
    for c in df.columns:
        if c.strip().lower() == name.strip().lower():
            return c
    return None


def fuzzy_candidates(terms, acronyms, args, idx):
    """{source_term: [(curie, label, kind, score), ...]} best-first, filtered to
    cell-relevant terms only, merged across the requested ontologies."""
    if not terms:
        return {}
    cand = {}
    for ac in acronyms:
        base_iris = co.CELL_BASE_IRIS if ac == "EFO" else ()
        result = text2term.map_terms(
            source_terms=terms,
            target_ontology=ac,
            base_iris=base_iris,
            excl_deprecated=True,
            mapper=MAPPERS[args.mapper],
            max_mappings=args.candidate_topk,
            min_score=args.candidate_floor,
            term_type=args.term_type,
            use_cache=(args.use_cache == "yes"),
            cache_folder=args.cache_folder,
            incl_unmapped=False,
        )
        if result is None or len(result) == 0:
            continue
        sc = _col(result, "Source Term")
        cc = _col(result, "Mapped Term CURIE")
        lc = _col(result, "Mapped Term Label")
        oc = _col(result, "Mapping Score")
        for _, r in result.iterrows():
            src, curie = r.get(sc), r.get(cc)
            if pd.isna(src) or pd.isna(curie) or not str(curie).strip():
                continue
            curie = str(curie).strip()
            kind = idx.id2kind.get(curie)
            if kind is None:            # protein / disease / assay -> drop
                continue
            score = float(r[oc]) if oc and not pd.isna(r[oc]) else float("nan")
            label = str(r[lc]).strip() if lc and not pd.isna(r.get(lc)) else \
                idx.id2label.get(curie, "")
            cand.setdefault(str(src), []).append((curie, label, kind, score))
    for src in cand:
        # de-dup by curie keeping best score, then sort
        best = {}
        for curie, label, kind, score in cand[src]:
            s = score if score == score else -1
            if curie not in best or s > best[curie][3]:
                best[curie] = (curie, label, kind, score)
        cand[src] = sorted(best.values(),
                           key=lambda t: (t[3] if t[3] == t[3] else -1), reverse=True)
    return cand


def main():
    args = parse_args()
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ckpt = Checkpoint(args.checkpoint_dir, out_dir)

    tsv_files = sorted(glob.glob(str(Path(args.input_dir) / "*.tsv")))
    print(f"Found {len(tsv_files)} TSV files in {args.input_dir}")

    frames = {}
    unique_terms = set()
    for f in tsv_files:
        df = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
        frames[f] = df
        col = _col(df, args.column)
        if col is None:
            print(f"  ! {Path(f).name}: no '{args.column}' column, passing through")
            continue
        for v in df[col].fillna("").map(str.strip):
            if v:
                unique_terms.add(v)

    terms = sorted(unique_terms)

    # Only terms not mapped by an earlier run go through text2term
    state = ckpt.read_json(TERMS_STATE, default={}) or {}
    resolved = {t: tuple(v) for t, v in (state.get("resolved") or {}).items()}
    pending = {t: v for t, v in (state.get("pending") or {}).items() if t in unique_terms}
    todo = [t for t in terms if t not in resolved]
    if resolved:
        print(f"↺ Resuming: {len(resolved)} of {len(terms)} distinct terms already mapped "
              f"in {args.checkpoint_dir}")

    if todo:
        acronyms = [a.strip() for a in args.ontologies.split(",") if a.strip()]
        print(f"Loading cell-relevant index from {acronyms} ...")
        idx = co.load_index(args.cache_folder, acronyms)
        print(f"  {len(idx.allowed_curies)} cell-relevant terms indexed "
              f"({len(idx.exact)} exact keys)")
        print(f"Mapping {len(todo)} distinct '{args.column}' values "
              f"(exact-first, then mapper={args.mapper} auto-accept>={args.min_score}) ...")
        _map_terms(todo, acronyms, args, idx, resolved, pending)
        ckpt.write_json({"resolved": {t: list(v) for t, v in resolved.items()},
                         "pending": pending}, TERMS_STATE)
    else:
        print("Nothing left to map; reusing checkpointed term decisions.")

    def _get(term, i, default=""):
        return resolved.get(term, ("", "", "", None, "unmapped"))[i] if term else default

    n_written = n_skipped = 0
    for f, df in frames.items():
        name = Path(f).name
        # A TSV finished by an earlier run is copied back
        if ckpt.restore(name):
            n_skipped += 1
            continue
        col = _col(df, args.column)
        if col is not None:
            keys = df[col].fillna("").map(str.strip)
            df["cell_line_efo_id"] = keys.map(lambda k: _get(k, 0))
            df["cell_line_efo_label"] = keys.map(lambda k: _get(k, 1))
            df["cell_line_efo_kind"] = keys.map(lambda k: _get(k, 2))
            df["cell_line_map_score"] = keys.map(lambda k: _get(k, 3, None))
            df["cell_line_map_method"] = keys.map(lambda k: _get(k, 4, "unmapped") if k else "unmapped")
        ckpt.emit_df(df, name, sep="\t", index=False)
        n_written += 1
        print(f"✓ Wrote {name}")
    if n_skipped:
        print(f"↺ Reused {n_skipped} TSV(s) already checkpointed; wrote {n_written}")

    ckpt.emit_json(pending, CANDIDATES_FILE)

    log_rows = [{"source_term": t, "efo_id": resolved[t][0], "efo_label": resolved[t][1],
                 "kind": resolved[t][2], "score": resolved[t][3], "method": resolved[t][4]}
                for t in terms]
    ckpt.emit_df(pd.DataFrame(log_rows), LOG_FILE, sep="\t", index=False)
    print(f"\n✓ Stage 1 complete! {len(pending)} term(s) -> {CANDIDATES_FILE} for LLM confirmation.")
    print(f"✓ Mapping log: {out_dir / LOG_FILE}")


def _map_terms(terms, acronyms, args, idx, resolved, pending):
    """Map `terms`, adding decisions to `resolved` and LLM candidates to `pending`."""
    # Exact pass. Missing-value markers are dropped so they can't fuzzy-match.
    remaining = []
    provisional = {}       # term -> short CVCL-only exact hit, deferred to the LLM
    for t in terms:
        if co.is_noise(t):
            resolved[t] = ("", "", "", None, "unmapped")
            continue
        hit = idx.exact_lookup(t)
        if hit:
            if hit[0].startswith("CVCL") and len(co.norm(t)) < co.CVCL_MIN_AUTOACCEPT_LEN:
                provisional[t] = hit          # ambiguous short abbreviation
                remaining.append(t)
            else:
                resolved[t] = (hit[0], hit[1], hit[2], 1.0, "text2term_exact")
        else:
            remaining.append(t)

    # Fuzzy pass over the rest
    candidates = fuzzy_candidates(remaining, acronyms, args, idx)

    method_tag = f"text2term_{args.mapper}"
    n_exact = len(terms) - len(remaining)
    n_auto = n_pending = n_unmapped = 0
    for t in remaining:
        cand = candidates.get(t, [])
        # A deferred short CVCL exact hit becomes the LLM's top candidate
        if t in provisional:
            h = provisional[t]
            cand = [(h[0], h[1], h[2], 1.0)] + [c for c in cand if c[0] != h[0]]
        top = cand[0] if cand else None
        # Never auto-accept a deferred abbreviation or a malignant phrase onto a benign term
        if t not in provisional and top and top[3] >= args.min_score and not (
                co.is_malignant(t) and not idx.is_precise_for_malignant(top[0], top[2])):
            resolved[t] = (top[0], top[1], top[2], top[3], method_tag)
            n_auto += 1
        elif cand:
            resolved[t] = ("", "", "", top[3], "pending_llm")
            pending[t] = [{"efo_id": c, "efo_label": l, "kind": k, "score": s}
                          for c, l, k, s in cand]
            n_pending += 1
        else:
            resolved[t] = ("", "", "", None, "unmapped")
            n_unmapped += 1

    print(f"✓ exact {n_exact}, fuzzy-auto {n_auto}, pending LLM {n_pending}, "
          f"unmapped {n_unmapped} (of {len(terms)} distinct)")


if __name__ == "__main__":
    main()
