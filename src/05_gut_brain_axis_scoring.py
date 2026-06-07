from pathlib import Path
import pandas as pd

print("Module 5 started: Gut-brain axis relevance scoring", flush=True)

INPUT_FILE = Path("results/ranked_bioactive_peptides.csv")
RESULTS_DIR = Path("results")

OUTPUT_FULL = RESULTS_DIR / "gut_brain_scored_peptides.csv"
OUTPUT_TOP = RESULTS_DIR / "gut_brain_candidate_peptides.csv"


def cap01(value):
    return max(0, min(1, value))


def classify_candidate(score):
    if score >= 0.75:
        return "strong_candidate_for_validation"
    elif score >= 0.55:
        return "moderate_candidate_for_validation"
    else:
        return "low_priority_candidate"


if not INPUT_FILE.exists():
    raise FileNotFoundError(f"Could not find {INPUT_FILE}. Run Module 4 first.")

print("Reading ranked bioactive peptides...", flush=True)
df = pd.read_csv(INPUT_FILE)

df = df.dropna(subset=["peptide_sequence"]).copy()
df["peptide_sequence"] = df["peptide_sequence"].astype(str)

print("Rows loaded:", len(df), flush=True)

print("Calculating gut-brain axis relevance proxies...", flush=True)

# Antioxidant proxy:
# Aromatic residues + moderate hydrophobicity are useful screening indicators.
df["antioxidant_proxy_score"] = (
    0.50 * df["aromatic_score"]
    + 0.30 * df["hydrophobicity_score"]
    + 0.20 * df["polarity_score"]
)

# Anti-inflammatory proxy:
# This is not proof of anti-inflammatory activity.
# It prioritises peptides with overall bioactivity + aromatic/proline features.
df["anti_inflammatory_proxy_score"] = (
    0.50 * df["bioactivity_score"]
    + 0.25 * df["aromatic_score"]
    + 0.25 * df["proline_score"]
)

# DPP-IV / gut hormone metabolism relevance proxy:
# Many DPP-IV inhibitory food peptides are short and often contain proline/hydrophobic residues.
df["dppiv_relevance_proxy_score"] = (
    0.40 * df["length_score"]
    + 0.30 * df["proline_score"]
    + 0.30 * df["hydrophobicity_score"]
)

# Neuropeptide-like screening proxy:
# Short peptides with aromatic or charged residues are prioritised.
df["neuropeptide_like_proxy_score"] = (
    0.35 * df["length_score"]
    + 0.25 * df["aromatic_score"]
    + 0.20 * df["charge_score"]
    + 0.20 * df["hydrophobicity_score"]
)

# Stability / practical candidate proxy:
# Small peptides with hydrophobic/proline residues may be more interesting candidates.
df["peptide_stability_proxy_score"] = (
    0.40 * df["molecular_weight_score"]
    + 0.30 * df["proline_score"]
    + 0.30 * df["hydrophobicity_score"]
)

df["gut_brain_relevance_score"] = (
    0.25 * df["antioxidant_proxy_score"]
    + 0.25 * df["anti_inflammatory_proxy_score"]
    + 0.20 * df["dppiv_relevance_proxy_score"]
    + 0.20 * df["neuropeptide_like_proxy_score"]
    + 0.10 * df["peptide_stability_proxy_score"]
)

df["gut_brain_candidate_class"] = df["gut_brain_relevance_score"].apply(classify_candidate)

df = df.sort_values("gut_brain_relevance_score", ascending=False)

df.to_csv(OUTPUT_FULL, index=False)
df.head(100).to_csv(OUTPUT_TOP, index=False)

print("Done!", flush=True)
print(f"Saved full gut-brain scored file: {OUTPUT_FULL}", flush=True)
print(f"Saved top gut-brain candidates: {OUTPUT_TOP}", flush=True)

print("\nTop gut-brain candidate peptides:")
print(
    df[
        [
            "peptide_sequence",
            "food_source",
            "protein_group",
            "digestion_method",
            "bioactivity_score",
            "gut_brain_relevance_score",
            "gut_brain_candidate_class",
        ]
    ].head(15)
)