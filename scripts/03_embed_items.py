import os
import numpy as np
import pandas as pd
from sentence_transformers import SentenceTransformer

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ITEMS_CSV = os.path.join(BASE_DIR, "data", "all_181_items.csv")
OUT_DIR = os.path.join(BASE_DIR, "data", "embeddings")
os.makedirs(OUT_DIR, exist_ok=True)

# Domain-general psychometric intensity & valence anchors (no Big Five construct leakage)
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


def compute_axes(model, item_embs, prefix):
    def mean_norm(texts):
        v = model.encode(texts, normalize_embeddings=True)
        m = np.mean(v, axis=0)
        return m / (np.linalg.norm(m) + 1e-12)

    hi_vec = mean_norm(HIGH_INTENSITY_ANCHORS)
    lo_vec = mean_norm(LOW_INTENSITY_ANCHORS)
    intensity_axis = hi_vec - lo_vec
    intensity_axis = intensity_axis / (np.linalg.norm(intensity_axis) + 1e-12)

    pos_vec = mean_norm(DESIRABILITY_POS_ANCHORS)
    neg_vec = mean_norm(DISTRESS_NEG_ANCHORS)
    valence_axis = pos_vec - neg_vec
    valence_axis = valence_axis / (np.linalg.norm(valence_axis) + 1e-12)

    return pd.DataFrame({
        f"{prefix}_intensity_axis": item_embs @ intensity_axis,
        f"{prefix}_high_anchor_cos": item_embs @ hi_vec,
        f"{prefix}_low_anchor_cos": item_embs @ lo_vec,
        f"{prefix}_valence_axis": item_embs @ valence_axis,
    })


def main():
    df = pd.read_csv(ITEMS_CSV)
    texts = df["item_text"].astype(str).tolist()
    print(f"Loaded {len(texts)} items from {ITEMS_CSV}")

    models = [
        ("BAAI/bge-base-en-v1.5", "bge_base_768.csv", "bge"),
        ("sentence-transformers/all-MiniLM-L6-v2", "minilm_384.csv", "minilm"),
    ]

    axes_frames = [df[["model", "trait", "item_id", "keying"]].reset_index(drop=True)]

    for model_name, out_file, prefix in models:
        print(f"Loading model: {model_name} ...")
        st_model = SentenceTransformer(model_name)
        embs = st_model.encode(texts, batch_size=32, normalize_embeddings=True, show_progress_bar=False)
        embs = np.asarray(embs, dtype=np.float64)
        assert not np.isnan(embs).any(), f"NaNs found in {model_name}"
        cols = [f"dim_{i+1}" for i in range(embs.shape[1])]
        emb_df = pd.DataFrame(embs, columns=cols)
        out_path = os.path.join(OUT_DIR, out_file)
        emb_df.to_csv(out_path, index=False)
        print(f"Saved {out_path} with shape {emb_df.shape}")

        axes_frames.append(compute_axes(st_model, embs, prefix))

    axes_df = pd.concat(axes_frames, axis=1)
    axes_path = os.path.join(OUT_DIR, "semantic_axes.csv")
    axes_df.to_csv(axes_path, index=False)
    print(f"Saved semantic axes to {axes_path} with shape {axes_df.shape}")


if __name__ == "__main__":
    main()
