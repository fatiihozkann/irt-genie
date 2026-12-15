import os
os.environ["HF_HUB_OFFLINE"] = "1"
os.environ["TRANSFORMERS_OFFLINE"] = "1"

import numpy as np
import pandas as pd
from sentence_transformers import SentenceTransformer

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN_CSV = os.path.join(BASE_DIR, "data", "study4_live_generated_items.csv")
OUT_DIR = os.path.join(BASE_DIR, "data", "embeddings")
os.makedirs(OUT_DIR, exist_ok=True)

HIGH_INTENSITY_ANCHORS = [
    "This completely and constantly describes me in every situation.",
    "I always experience this at an extreme level without exception.",
    "I am intensely and overwhelmingly driven by this every single day.",
    "I thrive on this and feel deeply compelled to do it constantly.",
    "This is an absolute and defining pattern of my daily behavior."
]

LOW_INTENSITY_ANCHORS = [
    "This only slightly or occasionally applies to me in mild situations.",
    "I sometimes notice a small tendency toward this, though not strongly.",
    "I rarely feel this way to a severe degree, only mildly at times.",
    "This describes a minor habit that happens only under certain conditions.",
    "I feel a subtle, occasional inclination toward this rather than an extreme."
]

DESIRABILITY_POS_ANCHORS = [
    "I treat people kindly, stay organized, and engage warmly with others.",
    "I act responsibly, help those in need, and explore ideas constructively.",
    "I maintain positive, disciplined, and cooperative habits in life."
]

DISTRESS_NEG_ANCHORS = [
    "I frequently feel anxious, sad, stressed, overwhelmed, or emotionally upset.",
    "I struggle with constant worry, nervousness, dread, and negative moods.",
    "I feel tense, insecure, easily rattled, and troubled about the future."
]


FACET_DESCRIPTORS = {
    "BigFive": {
        "agreeableness": "Big Five Agreeableness: cooperative, compassionate, trustworthy, humble",
        "conscientiousness": "Big Five Conscientiousness: organized, responsible, disciplined, prudent",
        "extraversion": "Big Five Extraversion: friendly, positive, assertive, energetic",
        "neuroticism": "Big Five Neuroticism: anxious, depressed, insecure, emotional",
        "openness": "Big Five Openness to Experience: creative, perceptual, curious, philosophical",
    },
    "AIAnxiety": {
        "learning_anxiety": "AI Learning Anxiety: cognitive overwhelm with AI complexity, inadequacy, intimidated by AI advancement",
        "job_replacement": "AI Job Replacement Anxiety: fear of professional obsolescence, replaceable skills, career insecurity",
        "sociotechnical_blindness": "AI Sociotechnical Blindness: powerless over societal AI impacts, overly dependent, privacy surveillance",
        "ai_configuration": "AI Configuration Anxiety: distrustful of AI opacity, uncertain how AI operates, doubting AI safety",
    },
}


def compute_axes(st_model, embs):
    def mean_norm(a_texts):
        v = st_model.encode(a_texts, normalize_embeddings=True)
        m = np.mean(v, axis=0)
        return m / (np.linalg.norm(m) + 1e-12)

    hi_v = mean_norm(HIGH_INTENSITY_ANCHORS)
    lo_v = mean_norm(LOW_INTENSITY_ANCHORS)
    int_axis = hi_v - lo_v
    int_axis /= (np.linalg.norm(int_axis) + 1e-12)

    pos_v = mean_norm(DESIRABILITY_POS_ANCHORS)
    neg_v = mean_norm(DISTRESS_NEG_ANCHORS)
    val_axis = pos_v - neg_v
    val_axis /= (np.linalg.norm(val_axis) + 1e-12)

    return embs @ int_axis, embs @ val_axis


def main():
    df = pd.read_csv(IN_CSV)
    texts = df["item_text"].astype(str).tolist()
    print(f"Loaded {len(texts)} Study 4 live items from {IN_CSV}")

    bge = SentenceTransformer("BAAI/bge-base-en-v1.5", local_files_only=True)
    bge_embs = np.asarray(bge.encode(texts, batch_size=32, normalize_embeddings=True, show_progress_bar=False), dtype=np.float64)
    assert not np.isnan(bge_embs).any(), "NaNs found in Study 4 BGE embeddings"

    bge_df = pd.DataFrame(bge_embs, columns=[f"dim_{i+1}" for i in range(bge_embs.shape[1])])
    bge_path = os.path.join(OUT_DIR, "study4_bge_768.csv")
    bge_df.to_csv(bge_path, index=False)
    print(f"Saved {bge_path} with shape {bge_df.shape}")
    bge_int, bge_val = compute_axes(bge, bge_embs)

    # Compute zero-shot semantic facet alignment cosine and domain margin
    target_cos = np.zeros(len(df), dtype=np.float64)
    facet_margin = np.zeros(len(df), dtype=np.float64)
    for dom, fdict in FACET_DESCRIPTORS.items():
        f_names = list(fdict.keys())
        f_vecs = np.asarray(bge.encode([fdict[k] for k in f_names], normalize_embeddings=True), dtype=np.float64)
        dom_mask = (df["domain"] == dom).values
        sims = bge_embs[dom_mask] @ f_vecs.T
        for row_i, global_i in enumerate(np.where(dom_mask)[0]):
            tr = df.iloc[global_i]["trait"]
            t_idx = f_names.index(tr)
            t_sim = sims[row_i, t_idx]
            other_max = np.max(np.delete(sims[row_i], t_idx))
            target_cos[global_i] = t_sim
            facet_margin[global_i] = t_sim - other_max

    mini = SentenceTransformer("sentence-transformers/all-MiniLM-L6-v2", local_files_only=True)
    mini_embs = np.asarray(mini.encode(texts, batch_size=32, normalize_embeddings=True, show_progress_bar=False), dtype=np.float64)
    assert not np.isnan(mini_embs).any(), "NaNs found in Study 4 MiniLM embeddings"

    mini_df = pd.DataFrame(mini_embs, columns=[f"dim_{i+1}" for i in range(mini_embs.shape[1])])
    mini_path = os.path.join(OUT_DIR, "study4_minilm_384.csv")
    mini_df.to_csv(mini_path, index=False)
    print(f"Saved {mini_path} with shape {mini_df.shape}")
    mini_int, mini_val = compute_axes(mini, mini_embs)

    axes_df = pd.DataFrame({
        "item_id": df["item_id"],
        "bge_intensity_axis": bge_int,
        "bge_valence_axis": bge_val,
        "minilm_intensity_axis": mini_int,
        "minilm_valence_axis": mini_val,
        "bge_target_facet_cos": target_cos,
        "bge_facet_margin": facet_margin,
    })
    axes_path = os.path.join(OUT_DIR, "study4_semantic_axes.csv")
    axes_df.to_csv(axes_path, index=False)
    print(f"Saved {axes_path} with shape {axes_df.shape}")


if __name__ == "__main__":
    main()
