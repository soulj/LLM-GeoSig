"""Run inference with vLLM for models unsloth cannot load, writing the same files as run_models.py.

All work is inside main() because vLLM's spawned engine re-imports this file.
"""
import os
import re
import csv
import json
import argparse
import time

SPECIAL_TOKENS = ["<|im_end|>", "<|im_start|>", "<|endoftext|>", "<|end_of_text|>",
                  "<s>", "</s>", "<pad>", "<eos>", "<bos>"]


def parse_args():
    parser = argparse.ArgumentParser(description="Run vLLM inference on eval dataset.")
    parser.add_argument("-m", "--model", type=str, required=True, help="Path to model directory")
    parser.add_argument("--dataset", type=str, required=True, help="Path to the Hugging Face dataset (save_to_disk dir or a downloaded parquet dataset dir)")
    parser.add_argument("--split", type=str, default=None, help="Dataset split to run inference on (default: auto-detect, preferring 'validation' then 'test')")
    parser.add_argument("--keep-title", action="store_true", help="Keep '# title:' lines in user messages (default removes them)")
    parser.add_argument("--keep-summary", action="store_true", help="Keep '# summary:' lines in user messages (default removes them)")
    parser.add_argument("--output-dir", type=str, default="validation_results", help="Directory where validation results (TSV + raw) will be saved")
    # Sampling defaults are the Qwen3.8 model card's (generation_config.json)
    parser.add_argument("--temperature", type=float, default=1.0)
    parser.add_argument("--top-p", type=float, default=0.95)
    parser.add_argument("--top-k", type=int, default=20)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--repetition-penalty", type=float, default=1.0, help="1.1 matches run_models.py")
    parser.add_argument("--max-new-tokens", type=int, default=20000)
    parser.add_argument("--max-model-len", type=int, default=32000)
    parser.add_argument("--max-num-seqs", type=int, default=128, help="Qwen3.8 is hybrid linear-attention: one L40S holds ~163 decode states after the FP8 weights")
    parser.add_argument("--gpu-memory-utilization", type=float, default=0.90)
    parser.add_argument("--reasoning-effort", type=str, default=None, help="Qwen3.8 template levels: xhigh, high, medium, low. Ignored if the template has no reasoning_effort switch")
    parser.add_argument("--quantization", type=str, default=None, help="vLLM quantization method, e.g. fp8 to quantise bf16 weights on load (the 57 GB Qwen3-30B fine-tune on one L40S)")
    parser.add_argument("--chat-template-kwargs", type=str, default=None, help="JSON dict passed to apply_chat_template")
    return parser.parse_args()


# Load eval dataset (as run_models.py)
def load_any(path):
    """Load a dataset produced either by save_to_disk (build mode) or a
    downloaded parquet dataset from the Hub (download mode)."""
    from datasets import load_from_disk, load_dataset
    try:
        return load_from_disk(path)
    except (FileNotFoundError, ValueError):
        return load_dataset(path)

def pick_eval_split(ds, requested=None):
    """Return the split to run inference on."""
    from datasets import Dataset
    if isinstance(ds, Dataset):
        return ds
    splits = list(ds.keys())
    if requested:
        if requested not in splits:
            raise KeyError(f"Requested split '{requested}' not in dataset (have: {splits})")
        return ds[requested]
    for cand in ("validation", "test"):
        if cand in ds:
            return ds[cand]
    non_train = [s for s in splits if s != "train"]
    chosen = (non_train or splits)[0]
    print(f"No 'validation'/'test' split found; using '{chosen}' (available: {splits})")
    return ds[chosen]

def clean_messages(messages, keep_title, keep_summary):
    new_messages = []
    for msg in messages:
        if msg["role"] == "assistant":
            continue
        content = msg["content"]
        if msg["role"] == "user":
            if not keep_title:
                content = re.sub(r"^#\s*title:.*(?:\n|$)", "", content,
                                 flags=re.MULTILINE | re.IGNORECASE)
            if not keep_summary:
                content = re.sub(r"^#\s*summary:.*(?:\n|$)", "", content,
                                 flags=re.MULTILINE | re.IGNORECASE)
            content = content.strip()
        new_messages.append({"role": msg["role"], "content": content})
    return new_messages


# LLM output parser (as run_models.py)
def parse_llm_output(output_text):
    groups = []
    if "Group 1:" in output_text:
        output_text = "Group 1:" + output_text.split("Group 1:", 1)[1]
    group_blocks = re.split(r"\n*Group \d+:", output_text)
    for block in group_blocks:
        if not block.strip():
            continue
        cell_line = re.search(r"Cell line: (.*)", block)
        pert_type = re.search(r"Perturbation method: (.*)", block)
        gene = re.search(r"Target gene: (.*)", block)
        control = re.search(r"Control: (.*)", block)
        case = re.search(r"Case: (.*)", block)
        if pert_type and gene and control and case:
            groups.append({
                "cell_line": cell_line.group(1).strip() if cell_line else "",
                "pert_type": pert_type.group(1).strip(),
                "perturbed_gene": gene.group(1).strip(),
                "control": [x.strip() for x in control.group(1).split(",")],
                "case": [x.strip() for x in case.group(1).split(",")]
            })
    return groups

def answer_from(prompt, text):
    """Drop the reasoning. An unclosed <think> means the model ran out of tokens, so no answer."""
    if "</think>" in text:
        return text.rsplit("</think>", 1)[1].strip()
    if prompt.rstrip().endswith("<think>"):
        return ""
    return re.sub(r"<think>.*?</think>", "", text, flags=re.DOTALL).strip()


def main():
    args = parse_args()
    print(args.model)

    import torch
    from transformers import AutoTokenizer
    from vllm import LLM, SamplingParams
    print("Loaded libraries")

    eval_dataset = pick_eval_split(load_any(args.dataset), args.split)

    # Build prompts
    tokenizer = AutoTokenizer.from_pretrained(args.model)
    template_src = tokenizer.chat_template or ""
    template_kwargs = json.loads(args.chat_template_kwargs) if args.chat_template_kwargs else {}
    if args.reasoning_effort:
        if "reasoning_effort" in template_src:
            template_kwargs["reasoning_effort"] = args.reasoning_effort
        else:
            print(f"WARNING: --reasoning-effort {args.reasoning_effort} ignored; the chat template has no reasoning_effort switch")
    print(f"chat template kwargs: {template_kwargs}")

    accessions = []
    prompts = []
    for i, record in enumerate(eval_dataset):
        accessions.append(record.get("metadata", {}).get("accession", f"sample{i}"))
        prompts.append(tokenizer.apply_chat_template(
            clean_messages(record["messages"], args.keep_title, args.keep_summary),
            tokenize=False, add_generation_prompt=True, **template_kwargs))
    print(prompts[0])

    # Generate
    llm_kwargs = {}
    with open(os.path.join(args.model, "config.json")) as f:
        # Qwen3.8 carries a vision tower we never use; skip profiling it
        if "vision_config" in json.load(f):
            llm_kwargs["limit_mm_per_prompt"] = {"image": 0, "video": 0}
    if args.quantization:
        llm_kwargs["quantization"] = args.quantization
    llm = LLM(
        model=args.model,
        max_model_len=args.max_model_len,
        max_num_seqs=args.max_num_seqs,
        gpu_memory_utilization=args.gpu_memory_utilization,
        seed=args.seed,
        # The system prompt is shared by every record, so prefill it once
        enable_prefix_caching=True,
        **llm_kwargs,
    )
    sampling_params = SamplingParams(
        temperature=args.temperature,
        top_p=args.top_p,
        top_k=args.top_k,
        max_tokens=args.max_new_tokens,
        repetition_penalty=args.repetition_penalty,
        seed=args.seed,
        # Keep </think> in the text whether or not the tokenizer marks it special
        skip_special_tokens=False,
    )
    print(f"Generating {len(prompts)} records: temperature={args.temperature} top_p={args.top_p} "
          f"top_k={args.top_k} max_new_tokens={args.max_new_tokens} seed={args.seed}")
    t0 = time.perf_counter()
    outputs = llm.generate(prompts, sampling_params)
    wall_seconds = time.perf_counter() - t0

    # Save outputs
    result_dir = args.output_dir
    os.makedirs(result_dir, exist_ok=True)

    # sanitize model name for filenames
    safe_model_name = args.model.strip("./").replace("/", "_")

    keep_flags = []
    if args.keep_title:
        keep_flags.append("keeptitle")
    if args.keep_summary:
        keep_flags.append("keepsummary")
    flag_suffix = "_" + "_".join(keep_flags) if keep_flags else ""

    # Not .tsv so it isn't read as predictions. gen_seconds is per-request latency, which overlaps.
    device_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else "cpu"
    timings_path = os.path.join(result_dir, "inference_timings.txt")
    timings_f = open(timings_path, "w", newline="", encoding="utf-8")
    timings_writer = csv.writer(timings_f, delimiter="\t")
    timings_writer.writerow(["accession", "model", "device", "batch_size",
                             "gen_seconds", "input_tokens", "output_tokens", "output_tokens_per_sec"])

    n_capped = 0
    total_output_tokens = 0
    for accession, prompt, out in zip(accessions, prompts, outputs):
        completion = out.outputs[0]
        output_text = completion.text
        for tok in SPECIAL_TOKENS:
            output_text = output_text.replace(tok, "")
        n_out = len(completion.token_ids)
        total_output_tokens += n_out
        n_capped += completion.finish_reason == "length"

        m = getattr(out, "metrics", None)
        secs = (m.finished_time - m.arrival_time) if m and getattr(m, "finished_time", None) else None
        timings_writer.writerow([accession, safe_model_name, device_name, args.max_num_seqs,
                                 f"{secs:.3f}" if secs else "NA", len(out.prompt_token_ids), n_out,
                                 f"{n_out / secs:.2f}" if secs else "NA"])

        outpath = os.path.join(result_dir, f"{accession}_{safe_model_name}{flag_suffix}.tsv")
        raw_outpath = os.path.join(result_dir, f"{accession}_{safe_model_name}{flag_suffix}_raw.txt")
        with open(raw_outpath, "w", encoding="utf-8") as f_raw:
            f_raw.write(output_text.strip())
        print(f"Saved raw LLM output to {raw_outpath}")

        pred_groups = parse_llm_output(answer_from(prompt, output_text))

        with open(outpath, "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(["cell_line", "pert_type", "perturbed_gene", "control", "case"])
            for group in pred_groups:
                writer.writerow([
                    group["cell_line"],
                    group["pert_type"],
                    group["perturbed_gene"],
                    ",".join(group["control"]),
                    ",".join(group["case"])
                ])
        print(f"Saved {len(pred_groups)} parsed groups to {outpath}")

    timings_f.close()
    print(f"Saved inference timings to {timings_path}")
    print(f"{len(outputs)} records in {wall_seconds:.0f}s wall, "
          f"{total_output_tokens / wall_seconds:.1f} output tokens/s; "
          f"{n_capped} hit max_new_tokens")


if __name__ == "__main__":
    main()
