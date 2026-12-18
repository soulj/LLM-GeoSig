#!/usr/bin/env python
"""
Confirm text2term's sub-threshold cell-line candidates with the local LLM.

The model is only loaded if some term is still pending.
"""
import os
import re
import csv
import json
import glob
import sys
import argparse
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from checkpoint import Checkpoint

CANDIDATES_FILE = "_cellline_candidates.json"
LOG_FILE = "cellline_normalization_log.tsv"
DECISIONS_LOG = "_llm_decisions.jsonl"

# CURIEs that live in EFO once cell lines / cell types / tissues are imported.
EFO_ID_RE = re.compile(r"\b(?:EFO|CL|UBERON|BTO|CVCL)[:_][0-9A-Za-z]+\b")


def parse_args():
    p = argparse.ArgumentParser(description="Confirm cell-line EFO candidates with the local LLM.")
    p.add_argument("-i", "--input-dir", required=True, help="Stage-1 output dir (TSVs + candidates json)")
    p.add_argument("-o", "--output-dir", required=True)
    p.add_argument("-m", "--model", required=True)
    p.add_argument("--column", default="cell_line")
    p.add_argument("--dataset-path", default="", help="HF dataset for GEO title/summary context (optional)")
    p.add_argument("--load-in-4bit", default="yes", choices=["yes", "no"])
    p.add_argument("--confirm", default="yes", choices=["yes", "no"],
                   help="If 'no', skip the LLM and pass TSVs through unchanged")
    p.add_argument("--checkpoint-dir", default="",
                   help="Persistent dir for incremental output + restart state. Each LLM "
                        "decision is appended there as it is made, so a killed run resumes "
                        "instead of re-querying the model; empty disables checkpointing.")
    return p.parse_args()


# GEO metadata, used as context
class GEOMetadataExtractor:
    def __init__(self, dataset_path: str):
        from datasets import load_from_disk
        print("Loading GEO metadata for context...")
        self.dataset = load_from_disk(dataset_path)
        self.accession_map = self._build_accession_map()

    def _build_accession_map(self) -> Dict[str, str]:
        accession_map = {}
        for split in self.dataset.keys():
            for example in self.dataset[split]:
                metadata = example.get("metadata", {})
                accession = metadata.get("accession")
                if not accession:
                    continue
                for msg in example.get("messages", []):
                    if msg["role"] != "user":
                        continue
                    matches = list(re.finditer(
                        r"Here is your sample table\.(.+?)--- END TABLE ---", msg["content"], re.DOTALL))
                    if matches:
                        accession_map[accession] = matches[-1].group(1).strip()
                        break
        return accession_map

    def get_context(self, tsv_filename: str) -> Optional[Dict]:
        match = re.match(r"(GSE\d+)", Path(tsv_filename).stem.replace("normalized_", ""))
        if not match:
            return None
        table = self.accession_map.get(match.group(1))
        if not table:
            return None
        title = re.search(r"^#\s*title:\s*(.+?)$", table, re.MULTILINE)
        summary = re.search(r"^#\s*summary:\s*(.+?)$", table, re.MULTILINE)
        return {"title": title.group(1).strip() if title else "",
                "summary": summary.group(1).strip() if summary else ""}


# Local LLM confirmer
class CellLineConfirmer:
    def __init__(self, model_path: str, load_in_4bit: str = "yes"):
        from unsloth import FastModel
        from unsloth.chat_templates import get_chat_template
        from transformers import AutoTokenizer

        print(f"Loading Unsloth model from {model_path}...")
        self.is_magistral = "magistral" in model_path.lower()

        if self.is_magistral:
            self.model, _ = FastModel.from_pretrained(
                model_name=model_path, max_seq_length=10048,
                load_in_4bit=(load_in_4bit.lower() == "yes"),
                load_in_8bit=False, full_finetuning=False,
            )
            self.tokenizer = AutoTokenizer.from_pretrained(model_path, use_fast=True)
            self.magistral_system_prompt = (
                "First draft your thinking process (inner monologue) until you arrive at a "
                "response. Format your response using Markdown, and use LaTeX for any "
                "mathematical equations. Write both your thoughts and the response in the same "
                "language as the input.\n\nYour thinking process must follow the template below:\n"
                "[THINK]\nYour thoughts or/and draft, like working through an exercise on scratch "
                "paper. Be as casual and as long as you want until you are confident to generate "
                "the response. Use the same language as the input.\n[/THINK]\n\nHere, provide a "
                "self-contained response.")
        else:
            self.model, self.tokenizer = FastModel.from_pretrained(
                model_name=model_path, max_seq_length=10000,
                load_in_4bit=(load_in_4bit.lower() == "yes"),
                load_in_8bit=False, full_finetuning=False,
            )
            self.tokenizer = get_chat_template(self.tokenizer, chat_template=self.pick_template(model_path))

        self.generation_kwargs = {
            "max_new_tokens": 1024, "temperature": 0, "top_p": 0.9,
            "repetition_penalty": 1.1, "do_sample": False,
        }
        print("✓ Model loaded successfully.")

    def pick_template(self, model_name: str) -> str:
        lname = model_name.lower()
        for key, tmpl in [("llama-3.2", "llama-3.2"), ("phi-4", "phi-4"), ("qwen3", "qwen3"),
                          ("gemma-3", "gemma-3"), ("mistral", "mistral"), ("magistral", "mistral")]:
            if key in lname:
                return tmpl
        return "llama-3.1"

    def _prepare_messages(self, prompt_text: str):
        messages = [{"role": "user", "content": prompt_text}]
        if self.is_magistral:
            messages.insert(0, {"role": "system", "content": self.magistral_system_prompt})
        return messages

    def confirm(self, term: str, candidates: List[Dict], geo_context: Optional[Dict]):
        prompt = self._build_prompt(term, candidates, geo_context)
        messages = self._prepare_messages(prompt)
        chat_text = self.tokenizer.apply_chat_template(messages, tokenize=False, add_generation_prompt=True)
        inputs = self.tokenizer(chat_text, return_tensors="pt").to(self.model.device)
        outputs = self.model.generate(**inputs, **self.generation_kwargs)
        generated = self.tokenizer.decode(
            outputs[0][len(inputs["input_ids"][0]):],
            skip_special_tokens=not self.is_magistral,
        ).replace("</s>", "").strip()
        print("Model output:\n", generated)
        return self._parse_response(generated, candidates)

    def _build_prompt(self, term: str, candidates: List[Dict], geo_context: Optional[dict]) -> str:
        lines = []
        for i, c in enumerate(candidates, 1):
            kind = c.get("kind", "")
            kind_txt = f"  [{kind}]" if kind else ""
            lines.append(f"{i}. EFO_ID: {c['efo_id']}  Label: {c['efo_label']}"
                         f"{kind_txt}  (similarity {c['score']:.2f})")
        cand_text = "\n".join(lines)
        geo = ""
        if geo_context and (geo_context.get("title") or geo_context.get("summary")):
            geo = (f"\nGEO experiment context:\nTitle: {geo_context.get('title', 'N/A')}\n"
                   f"Summary: {geo_context.get('summary', 'N/A')}\n")
        return f"""You are a bioinformatics expert normalising a sample's biological source annotation to the EFO ontology.

The annotation may be an immortalised cell line, a primary cell type, or a tissue. Each candidate is tagged [cell_line], [cell_type], or [tissue].

Original annotation from the experiment: "{term}"
{geo}
Candidate EFO terms (from lexical matching, may include wrong entries):
{cand_text}

Task: choose the SINGLE candidate that is the correct EFO term for "{term}", or answer NONE.

Instructions:
1. A short code often abbreviates a longer official name (e.g. "H1299" is the cell line "NCI-H1299"); pick the [cell_line] candidate that expands it.
2. NAMED cell line: never fall back to a generic parent. Do not map "H1299 cells" to "cell" or to a whole-tissue term.
3. PRIMARY CELL TYPE described with a qualifier that has no exact class (e.g. "synovial fibroblasts", "monocyte-derived macrophages", "CD34+ cells"): the correct answer IS the generic parent [cell_type] (fibroblast, macrophage, hematopoietic stem cell). Choosing the generic cell type is right here, NOT wrong.
4. CANCER/TUMOUR with no specifically-named cell line among the candidates: answer NONE. Do not map it to a normal cell type, a tissue, a disease, or a generic "... cancer cell lines" grouping.
5. Reject any candidate that is really a protein, gene, disease, or assay even if the text looks similar (e.g. "PC9" is a cell line, not the PCSK9 protein).
6. Use the experiment context to break ties.

Respond ONLY in this format:
EFO_ID: [the chosen EFO id exactly as written above, or NONE]
REASONING: [one short sentence]"""

    def _parse_response(self, response: str, candidates: List[Dict]):
        valid = {c["efo_id"]: c for c in candidates}
        m = re.search(r"EFO_ID:\s*(.+)", response, re.IGNORECASE)
        chosen = m.group(1).strip() if m else ""
        if chosen.upper().startswith("NONE"):
            return None
        ids = EFO_ID_RE.findall(chosen) or EFO_ID_RE.findall(response)
        for cid in ids:
            if cid in valid:
                return valid[cid]
        return None


def _load_frames(input_dir, column):
    frames = {}
    for f in sorted(glob.glob(str(Path(input_dir) / "*.tsv"))):
        frames[f] = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
    return frames


def main():
    args = parse_args()
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ckpt = Checkpoint(args.checkpoint_dir, out_dir)

    cand_path = Path(args.input_dir) / CANDIDATES_FILE
    pending = {}
    if cand_path.exists():
        with open(cand_path, encoding="utf-8") as fh:
            pending = json.load(fh)

    frames = _load_frames(args.input_dir, args.column)

    # Nothing to confirm, so copy the TSVs through
    if args.confirm == "no" or not pending:
        reason = "confirmation disabled" if args.confirm == "no" else "no pending terms"
        print(f"{reason.capitalize()}; passing TSVs through unchanged (model not loaded).")
        for f, df in frames.items():
            name = Path(f).name
            if not ckpt.restore(name):
                ckpt.emit_df(df, name, sep="\t", index=False)
        return

    print(f"{len(pending)} term(s) pending LLM confirmation.")

    # Which file does each pending term first appear in (for GEO context)?
    term_file = {}
    for f, df in frames.items():
        col = next((c for c in df.columns if c.lower() == args.column.lower()), None)
        if col is None:
            continue
        for v in df[col].fillna("").map(str.strip):
            if v in pending and v not in term_file:
                term_file[v] = Path(f).name

    # Decisions from an earlier run are replayed from the append log
    decisions = {r["term"]: (r["efo_id"], r["efo_label"], r.get("kind", ""),
                             r.get("score"), r["method"])
                 for r in ckpt.read_jsonl(DECISIONS_LOG) if r.get("term") in pending}
    todo = [t for t in pending if t not in decisions]
    if decisions:
        print(f"↺ Resuming: {len(decisions)} decision(s) replayed from "
              f"{args.checkpoint_dir}, {len(todo)} left to confirm.")

    # Only pay for the model load if there is something left to ask it.
    if todo:
        geo = None
        if args.dataset_path:
            try:
                geo = GEOMetadataExtractor(args.dataset_path)
            except Exception as e:
                print(f"! Could not load GEO context ({e}); proceeding without it.")

        confirmer = CellLineConfirmer(args.model, args.load_in_4bit)

        for i, term in enumerate(todo, 1):
            ctx = geo.get_context(term_file.get(term, "")) if geo else None
            choice = confirmer.confirm(term, pending[term], ctx)
            if choice:
                d = (choice["efo_id"], choice["efo_label"],
                     choice.get("kind", ""), choice["score"], "llm_confirmed")
                print(f"  [{i}/{len(todo)}] ✓ {term} -> {choice['efo_id']} ({choice['efo_label']})")
            else:
                d = ("", "", "", None, "llm_rejected")
                print(f"  [{i}/{len(todo)}] ✗ {term} -> no confident EFO match")
            decisions[term] = d
            # Persisted before moving on, so a kill here costs one term at most.
            ckpt.append_jsonl({"term": term, "efo_id": d[0], "efo_label": d[1],
                               "kind": d[2], "score": d[3], "method": d[4]}, DECISIONS_LOG)
    else:
        print("All pending terms already confirmed; model not loaded.")

    # Write only once every decision is known, so a checkpointed TSV is complete
    n_skipped = 0
    for f, df in frames.items():
        name = Path(f).name
        if ckpt.restore(name):
            n_skipped += 1
            continue
        col = next((c for c in df.columns if c.lower() == args.column.lower()), None)
        if col is not None and "cell_line_map_method" in df.columns:
            keys = df[col].fillna("").map(str.strip)
            mask = df["cell_line_map_method"] == "pending_llm"
            for idx in df.index[mask]:
                d = decisions.get(keys[idx])
                if d is None:
                    continue
                df.at[idx, "cell_line_efo_id"] = d[0]
                df.at[idx, "cell_line_efo_label"] = d[1]
                if "cell_line_efo_kind" in df.columns:
                    df.at[idx, "cell_line_efo_kind"] = d[2]
                df.at[idx, "cell_line_map_score"] = d[3]
                df.at[idx, "cell_line_map_method"] = d[4]
        ckpt.emit_df(df, name, sep="\t", index=False)
        print(f"✓ Wrote {name}")
    if n_skipped:
        print(f"↺ Reused {n_skipped} TSV(s) already checkpointed.")

    # Refresh the mapping log with the confirmed decisions
    log_in = Path(args.input_dir) / LOG_FILE
    if log_in.exists():
        log = pd.read_csv(log_in, sep="\t", dtype=str, keep_default_na=False)
        for i, row in log.iterrows():
            d = decisions.get(row["source_term"])
            if d is not None:
                log.at[i, "efo_id"], log.at[i, "efo_label"] = d[0], d[1]
                if "kind" in log.columns:
                    log.at[i, "kind"] = d[2]
                log.at[i, "score"] = "" if d[3] is None else d[3]
                log.at[i, "method"] = d[4]
        ckpt.emit_df(log, LOG_FILE, sep="\t", index=False)

    print("\n✓ Stage 2 complete.")


if __name__ == "__main__":
    main()
