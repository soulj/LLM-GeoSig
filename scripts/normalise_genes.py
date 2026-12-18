import os
import sys
import re
import csv
import argparse
from pathlib import Path
from typing import List, Dict, Optional
from datasets import load_from_disk

from unsloth import FastModel
from unsloth.chat_templates import get_chat_template
from transformers import AutoTokenizer, GenerationMixin

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gene_lookup import OfflineGeneDB, TargetRules

# Argument parsing
parser = argparse.ArgumentParser(description="Normalize gene symbols using offline database with Unsloth LLM.")
parser.add_argument("-i", "--input-dir", type=str, required=True)
parser.add_argument("-o", "--output-dir", type=str, required=True)
parser.add_argument("-m", "--model", type=str, required=True)
parser.add_argument("--gene-db", type=str, default="gene_database")
parser.add_argument("--target-refs", type=str, default="target_refs",
                    help="HGNC, miRBase and circBase files from DOWNLOAD_TARGET_REFS")
parser.add_argument("--dataset-path", type=str, default="training_huggingface_withdetail")
parser.add_argument("--top-k", type=int, default=5)
parser.add_argument("--load-in-4bit", type=str, default="yes", choices=["yes", "no"])
args = parser.parse_args()


# Patch transformers cache
original_f = GenerationMixin._prepare_cache_for_generation
def patched_f(self, generation_config, model_kwargs, assistant_model, batch_size, max_cache_length, device):
    generation_config.cache_implementation = 'dynamic'
    return original_f(self, generation_config, model_kwargs, assistant_model, batch_size, max_cache_length, device)
GenerationMixin._prepare_cache_for_generation = patched_f


# GEO Metadata Extractor
class GEOMetadataExtractor:
    def __init__(self, dataset_path: str):
        print("Loading GEO metadata...")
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
                messages = example.get("messages", [])
                table_section = ""
                for msg in messages:
                    if msg["role"] != "user":
                        continue
                    content = msg["content"]
                    matches = list(re.finditer(r"Here is your sample table\.(.+?)--- END TABLE ---", content, re.DOTALL))
                    if matches:
                        table_section = matches[-1].group(1).strip()
                        break
                if table_section:
                    accession_map[accession] = table_section
        return accession_map

    def get_metadata(self, tsv_filename: str) -> Optional[Dict]:
        match = re.match(r"(GSE\d+)", Path(tsv_filename).stem)
        if not match:
            return None
        accession = match.group(1)
        table_section = self.accession_map.get(accession)
        if not table_section:
            return None

        title = ""
        summary = ""
        title_match = re.search(r"^#\s*title:\s*(.+?)$", table_section, re.MULTILINE)
        if title_match:
            title = title_match.group(1).strip()
        summary_match = re.search(r"^#\s*summary:\s*(.+?)$", table_section, re.MULTILINE)
        if summary_match:
            summary = summary_match.group(1).strip()
        return {"title": title, "summary": summary, "table": table_section}


# Gene Normalizer (Unsloth LLM)
class GeneNormalizer:
    def __init__(self, model_path: str, load_in_4bit: str = "yes"):
        print(f"Loading Unsloth model from {model_path}...")
        self.is_magistral = "magistral" in model_path.lower()

        if self.is_magistral:
            self.model, _ = FastModel.from_pretrained(
                model_name=model_path,
                max_seq_length=10048,
                load_in_4bit=(load_in_4bit.lower() == "yes"),
                load_in_8bit=False,
                full_finetuning=False,
            )
            self.tokenizer = AutoTokenizer.from_pretrained(model_path, use_fast=True)

            self.magistral_system_prompt = """First draft your thinking process (inner monologue) until you arrive at a response. Format your response using Markdown, and use LaTeX for any mathematical equations. Write both your thoughts and the response in the same language as the input.

Your thinking process must follow the template below:
[THINK]
Your thoughts or/and draft, like working through an exercise on scratch paper. Be as casual and as long as you want until you are confident to generate the response. Use the same language as the input.
[/THINK]

Here, provide a self-contained response."""
        else:
            self.model, self.tokenizer = FastModel.from_pretrained(
                model_name=model_path,
                max_seq_length=10000,
                load_in_4bit=(load_in_4bit.lower() == "yes"),
                load_in_8bit=False,
                full_finetuning=False,
            )
            self.tokenizer = get_chat_template(self.tokenizer, chat_template=self.pick_template(model_path))

        self.generation_kwargs = {
            "max_new_tokens": 1024,
            "temperature": 0,
            "top_p": 0.9,
            "repetition_penalty": 1.1,
            "do_sample": False,
        }
        print("✓ Model loaded successfully.")

    def pick_template(self, model_name: str) -> str:
        lname = model_name.lower()
        if "llama-3.2" in lname:
            return "llama-3.2"
        elif "phi-4" in lname:
            return "phi-4"
        elif "qwen3" in lname:
            return "qwen3"
        elif "gemma-3" in lname:
            return "gemma-3"
        elif "mistral" in lname or "magistral" in lname:
            return "mistral"
        else:
            return "llama-3.1"

    def _prepare_messages(self, prompt_text: str):
        messages = [{"role": "user", "content": prompt_text}]
        if self.is_magistral:
            if messages and messages[0]["role"] == "system":
                messages[0]["content"] = self.magistral_system_prompt + "\n\n" + messages[0]["content"]
            else:
                messages.insert(0, {"role": "system", "content": self.magistral_system_prompt})
        return messages

    def normalize_gene(self, original_gene, candidates, geo_metadata=None):
        prompt = self._build_prompt(original_gene, candidates, geo_metadata)
        messages = self._prepare_messages(prompt)
        chat_text = self.tokenizer.apply_chat_template(messages, tokenize=False, add_generation_prompt=True)

        inputs = self.tokenizer(chat_text, return_tensors="pt").to(self.model.device)
        outputs = self.model.generate(**inputs, **self.generation_kwargs)

        generated_text = self.tokenizer.decode(
            outputs[0][len(inputs["input_ids"][0]):],
            skip_special_tokens=not self.is_magistral
        ).replace("</s>", "").strip()

        print("Model output:\n", generated_text)
        return self._parse_response(generated_text, original_gene)

    def _build_prompt(self, original: str, candidates: list, geo_metadata: Optional[dict]) -> str:
        candidate_info = []
        for i, gene in enumerate(candidates[:8], 1):
            synonyms = ", ".join(gene.get("synonyms", []) or ["None"])
            summary = gene.get("summary", "")
            summary_text = summary[:1000] + "..." if len(summary) > 1000 else summary or "No summary available"
            candidate_info.append(
                f"{i}. Symbol: {gene['symbol']}\n"
                f"   Description: {gene.get('description', 'No description')}\n"
                f"   Synonyms: {synonyms}\n"
                f"   Summary: {summary_text}"
            )
        candidates_text = "\n\n".join(candidate_info)
        geo_context = ""
        if geo_metadata:
            geo_context = f"\nGEO Experiment Context:\nTitle: {geo_metadata.get('title', 'N/A')}\nSummary: {geo_metadata.get('summary', 'N/A')}\n"
        return f"""You are a bioinformatics expert normalizing gene symbols from gene expression experiments.

Original gene symbol from experiment: "{original}"

{geo_context}

Candidate genes from NCBI database:
{candidates_text}

Task: Determine which ONE of these candidate genes is the correct match for "{original}".

Instructions:
1. Check if "{original}" appears exactly in any candidate's synonym list.
2. Consider case-insensitive matches.
3. Review experimental context for biological relevance.
4. Prioritize exact synonym matches over contextual matches.

Respond ONLY in this format:
SYMBOL: [official gene symbol]
REASONING: [brief reasoning mentioning if found as synonym or contextually related]"""

    def _parse_response(self, response: str, original: str):
        symbol_match = re.search(r"SYMBOL:\s*([A-Z0-9-]+)", response, re.IGNORECASE)
        reasoning_match = re.search(r"REASONING:\s*(.+?)(?:\n|$)", response, re.IGNORECASE | re.DOTALL)
        symbol = symbol_match.group(1).upper() if symbol_match else original
        reasoning = reasoning_match.group(1).strip() if reasoning_match else "No reasoning provided"
        return symbol, reasoning


# One gene name
TARGET_COLS = ["target_id", "entrez_id", "biotype", "host_gene"]


def normalise_one(original_gene, gene_db, rules, normalizer, geo_metadata):
    known = rules.known_name(original_gene, (geo_metadata or {}).get("table", ""))
    if known:
        return known

    # circRNA and miRNA rules first, as names like MIR16 are also gene aliases
    for rule in (rules.circrna, rules.mirna):
        result = rule(original_gene)
        if result:
            return result

    direct_match = gene_db.direct_lookup(original_gene)
    if direct_match:
        return {"normalized_gene": direct_match["symbol"], "method": "direct",
                "reasoning": "Exact match in database", "host_gene": "",
                **rules.annotate(direct_match["symbol"], direct_match["gene_id"])}

    result = rules.id_pattern(original_gene)
    if result:
        return result

    result = rules.approved_name(original_gene)
    if result:
        return result

    candidates = gene_db.fuzzy_lookup(original_gene, limit=args.top_k)
    if not candidates:
        alias = rules.unique_alias(original_gene)
        if alias:
            return alias
        return {"normalized_gene": original_gene, "method": "unmatched",
                "reasoning": "No candidates found", "target_id": "", "entrez_id": "",
                "biotype": "", "host_gene": ""}

    normalized, reasoning = normalizer.normalize_gene(original_gene, candidates, geo_metadata)
    chosen = next((g for g in candidates if g["symbol"].upper() == normalized), None)
    if chosen:
        normalized = chosen["symbol"]
    target = rules.annotate(normalized, chosen["gene_id"] if chosen else None)
    if not target["target_id"]:
        alias = rules.unique_alias(original_gene)
        if alias:
            return alias
    return {"normalized_gene": normalized, "method": "llm", "reasoning": reasoning,
            "host_gene": "", **target}


# Main normalization pipeline
def normalize_tsv_files():
    gene_db = OfflineGeneDB(args.gene_db)
    rules = TargetRules(args.target_refs)
    geo_extractor = GEOMetadataExtractor(args.dataset_path)
    normalizer = GeneNormalizer(args.model, args.load_in_4bit)

    os.makedirs(args.output_dir, exist_ok=True)
    tsv_files = list(Path(args.input_dir).glob("*.tsv"))
    print(f"\nFound {len(tsv_files)} TSV files to process")

    all_normalizations = []

    for tsv_file in tsv_files:
        print(f"\n{'='*60}\nProcessing: {tsv_file.name}\n{'='*60}")
        with open(tsv_file, "r", encoding="utf-8") as f:
            reader = csv.DictReader(f, delimiter="\t")
            rows = list(reader)


        if not rows:
            print(f"Skipping {tsv_file.name}: no data rows")
            continue

        geo_metadata = geo_extractor.get_metadata(tsv_file.name)
        normalized_rows = []

        seen_rows = set()

        for row in rows:
            original_gene = row["perturbed_gene"].strip()
            row_key = tuple(row[col] for col in reader.fieldnames)
            if row_key in seen_rows:
                print(f"  ↷ Skipping duplicate row: {original_gene}")
                continue
            seen_rows.add(row_key)

            result = normalise_one(original_gene, gene_db, rules, normalizer, geo_metadata)
            row["normalized_gene"] = result["normalized_gene"]
            row["normalization_method"] = result["method"]
            row["normalization_reasoning"] = result["reasoning"]
            row["pert_name_original"] = original_gene
            for col in TARGET_COLS:
                row[col] = result.get(col, "")
            normalized_rows.append(row)
            all_normalizations.append({
                "file": tsv_file.name,
                "original": original_gene,
                "normalized": result["normalized_gene"],
                "method": result["method"],
                "reasoning": result["reasoning"],
                **{col: row[col] for col in TARGET_COLS},
            })

        # Write normalized TSV
        output_file = Path(args.output_dir) / f"normalized_{tsv_file.name}"
        with open(output_file, "w", newline="", encoding="utf-8") as f:
            fieldnames = ["cell_line", "pert_type", "perturbed_gene", "normalized_gene",
                          "normalization_method", "normalization_reasoning", "control", "case",
                          "pert_name_original", *TARGET_COLS]
            writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            writer.writerows(normalized_rows)
        print(f"✓ Saved: {output_file.name}")

    # Write full log
    log_file = Path(args.output_dir) / "normalization_log.txt"
    with open(log_file, "w", newline="", encoding="utf-8") as f:
        fieldnames = ["file", "original", "normalized", "method", "reasoning", *TARGET_COLS]
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(all_normalizations)
    print(f"\n✓ Complete! Normalized {len(all_normalizations)} genes\n✓ Log: {log_file}")


if __name__ == "__main__":
    normalize_tsv_files()
