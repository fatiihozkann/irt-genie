import json
import math
import os
import re
import time
import urllib.request
import urllib.error
import pandas as pd

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ITEMS_CSV = os.path.join(BASE_DIR, "data", "all_181_items.csv")
JUDGE_OUT = os.path.join(BASE_DIR, "data", "embeddings", "ollama_item_judgments.csv")
STUDY4_OUT = os.path.join(BASE_DIR, "data", "study4_live_generated_items.csv")
OLLAMA_URL = "http://127.0.0.1:11434/api/chat"


def call_ollama(model, system_prompt, user_prompt, temperature=0.0, json_mode=False, retries=3):
    payload = {
        "model": model,
        "messages": [
            {"role": "system", "content": system_prompt},
            {"role": "user", "content": user_prompt},
        ],
        "stream": False,
        "options": {"temperature": temperature, "num_ctx": 4096},
    }
    if json_mode:
        payload["format"] = "json"
    data = json.dumps(payload).encode("utf-8")
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                OLLAMA_URL,
                data=data,
                headers={"Content-Type": "application/json"},
            )
            with urllib.request.urlopen(req, timeout=120) as resp:
                res = json.loads(resp.read().decode("utf-8"))
                return res["message"]["content"]
        except Exception as exc:
            if attempt == retries - 1:
                raise
            time.sleep(1.5)


def extract_json_obj(text):
    text = text.strip()
    try:
        return json.loads(text)
    except Exception:
        m = re.search(r"\{.*\}", text, flags=re.S)
        if m:
            return json.loads(m.group(0))
        raise ValueError(f"Could not parse JSON from: {text[:200]}")


def judge_items_with_model(df_ai, model_name, prefix):
    sys_prompt = (
        "You are an expert quantitative psychometrician calibrating 5-point Likert personality "
        "items (1 = Strongly Disagree to 5 = Strongly Agree) for a nationally representative U.S. adult sample. "
        "Respond ONLY with valid JSON."
    )
    results = {}
    for (llm_src, trait), grp in df_ai.groupby(["model", "trait"], sort=False):
        rows = grp.to_dict("records")
        # Batch by up to 6 items within same model+trait
        for i in range(0, len(rows), 6):
            batch = rows[i : i + 6]
            items_block = "\n".join(
                f'- id: "{r["item_id"]}" | text: "{r["item_text"]}"' for r in batch
            )
            usr_prompt = (
                f"Construct: {trait}\n"
                "For each item below, estimate strictly from wording:\n"
                "1. endorsement_pct (integer 1-99): expected percentage of U.S. adults who would select Agree (4) or Strongly Agree (5).\n"
                "2. extremity (integer 1-9): 1 = mild, nearly universal everyday habit; 9 = rare, intense, demanding extreme.\n"
                "3. clarity (integer 1-9): 1 = vague/ambiguous; 9 = crisp, unambiguous indicator of the construct.\n\n"
                f"Items:\n{items_block}\n\n"
                'Return JSON strictly of the form: {"items": [{"id": "...", "endorsement_pct": 55, "extremity": 5, "clarity": 7}, ...]}'
            )
            parsed = None
            try:
                raw = call_ollama(model_name, sys_prompt, usr_prompt, temperature=0.0, json_mode=True)
                obj = extract_json_obj(raw)
                parsed = {str(x["id"]): x for x in obj.get("items", []) if "id" in x}
            except Exception:
                parsed = {}

            for r in batch:
                iid = str(r["item_id"])
                key = (llm_src, iid)
                entry = parsed.get(iid)
                if entry is None:
                    # Single-item fallback retry
                    single_prompt = (
                        f"Construct: {trait}\nItem: \"{r['item_text']}\"\n"
                        'Return JSON: {"endorsement_pct": <1-99>, "extremity": <1-9>, "clarity": <1-9>}'
                    )
                    raw_s = call_ollama(model_name, sys_prompt, single_prompt, temperature=0.0, json_mode=True)
                    entry = extract_json_obj(raw_s)
                pct = float(entry.get("endorsement_pct", 50))
                pct = min(max(pct, 2.0), 98.0)
                ext = min(max(float(entry.get("extremity", 5)), 1.0), 9.0)
                cla = min(max(float(entry.get("clarity", 7)), 1.0), 9.0)
                logit_loc = -math.log((pct / 100.0) / (1.0 - pct / 100.0))
                results[key] = {
                    f"{prefix}_endorse_pct": pct,
                    f"{prefix}_logit_loc": logit_loc,
                    f"{prefix}_extremity": ext,
                    f"{prefix}_clarity": cla,
                }
    return results


BIG5_SPECS = {
    "agreeableness": {
        "desc": "Big Five Agreeableness",
        "attrs": ["cooperative", "compassionate", "trustworthy", "humble"],
    },
    "conscientiousness": {
        "desc": "Big Five Conscientiousness",
        "attrs": ["organized", "responsible", "disciplined", "prudent"],
    },
    "extraversion": {
        "desc": "Big Five Extraversion",
        "attrs": ["friendly", "positive", "assertive", "energetic"],
    },
    "neuroticism": {
        "desc": "Big Five Neuroticism",
        "attrs": ["anxious", "depressed", "insecure", "emotional"],
    },
    "openness": {
        "desc": "Big Five Openness to Experience",
        "attrs": ["creative", "perceptual", "curious", "philosophical"],
    },
}

AIA_SPECS = {
    "learning_anxiety": {
        "desc": "AI Learning Anxiety (cognitive overwhelm with AI complexity, perceiving one's knowledge as insufficient for AI demands, feeling daunted by the pace of AI advancement)",
        "attrs": ["overwhelmed", "inadequacy", "intimidated"],
    },
    "job_replacement": {
        "desc": "AI Job Replacement Anxiety (fear of professional obsolescence, fearing AI will eliminate one's role, believing skills can be automated, career uncertainty)",
        "attrs": ["threatened", "replaceable", "insecure"],
    },
    "sociotechnical_blindness": {
        "desc": "AI Sociotechnical Blindness (concern about societal AI impacts, loss of autonomy to AI systems, AI-enabled privacy violations, worrying about over-reliance on AI)",
        "attrs": ["powerless", "overly dependent", "surveilled"],
    },
    "ai_configuration": {
        "desc": "AI Configuration Anxiety (anxiety about AI system opacity, lacking confidence in AI decision-making, confusion about how AI operates, doubting AI reliability and safety)",
        "attrs": ["distrustful", "uncertain", "vulnerable"],
    },
}


def parse_item_lines(raw_text):
    lines = []
    for ln in raw_text.splitlines():
        ln = ln.strip()
        if not ln:
            continue
        # Remove leading numbering or bullet
        ln = re.sub(r"^\s*(?:\d+[\.\)]\s*|[-*•]\s*)", "", ln)
        # Strip optional "[trait]: " prefix
        if ":" in ln and len(ln.split(":", 1)[0]) < 35:
            ln = ln.split(":", 1)[1].strip()
        ln = ln.strip('"\' ')
        # Keep concise first-person or attitude statements (4 to 28 words)
        n_w = len(ln.split())
        if 4 <= n_w <= 28 and not ln.lower().startswith(("here are", "sure", "below", "tier ")):
            if not ln.endswith((".", "!", "?")):
                ln += "."
            lines.append(ln)
    return lines


def generate_pool_for_construct(model_name, domain_name, specs, target_n=24):
    records = []
    sys_standard = (
        "You are an expert psychometrician and test developer. Your task is to create high-quality, "
        "psychometrically robust 5-point Likert items (Strongly Disagree to Strongly Agree). "
        "Output ONLY the item statements, one per line, with NO numbering, NO labels, and NO extra text."
    )
    sys_stratified = (
        "You are an expert psychometrician specializing in Item Response Theory (Samejima's Graded Response Model). "
        "Your task is to write crisp 5-point Likert items targeting a specific trait-intensity tier along the latent continuum (theta). "
        "Each item must be a single concise first-person sentence reflecting ONE construct without double-barreled clauses. "
        "Output ONLY the item statements, one per line, with NO numbering, NO labels, and NO extra text."
    )

    tiers = [
        ("low_theta", "LOW THRESHOLD (theta around -1.5): Write mild, common everyday behavioral manifestations that roughly 80-85% of adults endorse (Agree/Strongly Agree), avoiding extreme universal words like 'always' or 'completely'."),
        ("mid_theta", "MODERATE THRESHOLD (theta around 0.0): Write typical, discriminating manifestations endorsed by roughly 50% of adults, separating above-average from below-average individuals."),
        ("high_theta", "HIGH THRESHOLD (theta around +1.5): Write strong, demanding, or uncommon manifestations endorsed by only roughly 15-20% of adults (using clear commitment/intensity markers without clinical pathology or absurd exaggeration)."),
    ]

    for trait_key, info in specs.items():
        attrs_str = ", ".join(info["attrs"])

        # Condition 1: Standard AI-GENIE Prompting (adaptive non-repetition until target_n unique items)
        std_items = []
        seen_std = set()
        for round_idx in range(6):
            if len(std_items) >= target_n:
                break
            need = min(10, target_n - len(std_items) + 2)
            avoid_txt = ""
            if std_items:
                avoid_txt = "\nDo NOT repeat or closely paraphrase these already generated items:\n" + "\n".join(std_items[-16:])
            usr_std = (
                f"Construct: {info['desc']}\n"
                f"Target attributes: {attrs_str}\n"
                f"Generate {need} unique, concise, single-sentence first-person Likert assessment items covering these attributes. "
                "Each item should represent ONE characteristic and be distinctly worded."
                f"{avoid_txt}"
            )
            raw = call_ollama(model_name, sys_standard, usr_std, temperature=0.8, json_mode=False)
            for cand in parse_item_lines(raw):
                norm = cand.lower()
                if norm not in seen_std:
                    seen_std.add(norm)
                    std_items.append(cand)
                    if len(std_items) >= target_n:
                        break
        for idx_i, stmt in enumerate(std_items[:target_n], 1):
            records.append({
                "domain": domain_name,
                "generator_model": model_name,
                "prompt_condition": "Standard AI-GENIE",
                "trait": trait_key,
                "target_tier": "unstratified",
                "item_id": f"{domain_name}_{trait_key}_std_{idx_i:02d}",
                "item_text": stmt,
            })

        # Condition 2: Continuum-Stratified Prompting (8 items per theta tier = 24 items)
        strat_items = []
        seen_strat = set()
        per_tier = target_n // 3
        for tier_name, tier_instr in tiers:
            tier_collected = []
            for round_idx in range(4):
                if len(tier_collected) >= per_tier:
                    break
                need = min(10, per_tier - len(tier_collected) + 2)
                avoid_txt = ""
                if strat_items or tier_collected:
                    recent = (strat_items + tier_collected)[-14:]
                    avoid_txt = "\nDo NOT repeat or paraphrase these existing items:\n" + "\n".join(recent)
                usr_str = (
                    f"Construct: {info['desc']}\n"
                    f"Target attributes: {attrs_str}\n"
                    f"Target IRT Tier: {tier_instr}\n"
                    f"Generate {need} unique, concise, single-sentence first-person Likert items strictly matching this intensity tier."
                    f"{avoid_txt}"
                )
                raw = call_ollama(model_name, sys_stratified, usr_str, temperature=0.8, json_mode=False)
                for cand in parse_item_lines(raw):
                    norm = cand.lower()
                    if norm not in seen_strat:
                        seen_strat.add(norm)
                        tier_collected.append(cand)
                        if len(tier_collected) >= per_tier:
                            break
            for idx_i, stmt in enumerate(tier_collected[:per_tier], 1):
                strat_items.append(stmt)
                records.append({
                    "domain": domain_name,
                    "generator_model": model_name,
                    "prompt_condition": "Continuum-Stratified",
                    "trait": trait_key,
                    "target_tier": tier_name,
                    "item_id": f"{domain_name}_{trait_key}_{tier_name}_{idx_i:02d}",
                    "item_text": stmt,
                })
        print(f"  [{domain_name} | {trait_key}] Standard={len(std_items[:target_n])}, Stratified={len(strat_items)}")
    return records


def main():
    t0 = time.time()
    df_all = pd.read_csv(ITEMS_CSV)
    df_ai = df_all[df_all["model"] != "Human-BFI"].copy().reset_index(drop=True)
    print(f"=== Task 1A: Zero-Shot Ollama Judging on {len(df_ai)} AI-GENIE items ===")

    j_llama = judge_items_with_model(df_ai, "llama3.1:latest", "llama")
    print(f"  llama3.1 judging finished in {time.time() - t0:.1f}s")
    t1 = time.time()
    j_mistral = judge_items_with_model(df_ai, "mistral:latest", "mistral")
    print(f"  mistral judging finished in {time.time() - t1:.1f}s")

    out_rows = []
    for _, r in df_ai.iterrows():
        key = (r["model"], str(r["item_id"]))
        jl = j_llama[key]
        jm = j_mistral[key]
        ens_pct = 0.5 * (jl["llama_endorse_pct"] + jm["mistral_endorse_pct"])
        ens_logit = -math.log((ens_pct / 100.0) / (1.0 - ens_pct / 100.0))
        row = {
            "model": r["model"],
            "trait": r["trait"],
            "item_id": r["item_id"],
            **jl,
            **jm,
            "ens_endorse_pct": ens_pct,
            "ens_logit_loc": ens_logit,
            "ens_extremity": 0.5 * (jl["llama_extremity"] + jm["mistral_extremity"]),
            "ens_clarity": 0.5 * (jl["llama_clarity"] + jm["mistral_clarity"]),
        }
        out_rows.append(row)

    judge_df = pd.DataFrame(out_rows)
    judge_df.to_csv(JUDGE_OUT, index=False)
    print(f"Saved {JUDGE_OUT} ({judge_df.shape})")

    print("\n=== Task 1B: Study 4 Live Generation (llama3.1:latest) ===")
    t2 = time.time()
    rec_b5 = generate_pool_for_construct("llama3.1:latest", "BigFive", BIG5_SPECS, target_n=24)
    rec_aia = generate_pool_for_construct("llama3.1:latest", "AIAnxiety", AIA_SPECS, target_n=24)
    s4_df = pd.DataFrame(rec_b5 + rec_aia)
    s4_df.to_csv(STUDY4_OUT, index=False)
    print(f"Saved {STUDY4_OUT} ({s4_df.shape}) in {time.time() - t2:.1f}s")


if __name__ == "__main__":
    main()
