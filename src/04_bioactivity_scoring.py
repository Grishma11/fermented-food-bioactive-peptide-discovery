from pathlib import Path
import pandas as pd

print("Module 4 started: Bioactivity scoring", flush=True)

INPUT_FILE = Path("data/processed/peptide_features.csv")
RESULTS_DIR = Path("results")
OUTPUT_FULL = RESULTS_DIR / "scored_bioactive_peptides.csv"
OUTPUT_TOP = RESULTS_DIR / "ranked_bioactive_peptides.csv"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)


def minmax_score(series):
    min_val = series.min()
    max_val = series.max()

    if max_val == min_val:
        return series * 0 + 0.5

    return (series - min_val) / (max_val - min_val)


def ideal_range_score(value, low, high):
    """
    Gives highest score if value is inside an ideal range.
    """
    if low <= value <= high:
        return 1.0
    if value < low:
        return max(0, value / low)
    return max(0, 1 - ((value - high) / high))


def classify_score(score):
    if score >= 0.75:
        return "high_priority"
    elif score >= 0.55:
        return "medium_priority"
    else:
        return "low_priority"


if not INPUT_FILE.exists():
    raise FileNotFoundError(f"Could not find {INPUT_FILE}. Run Module 3 first.")

print("Reading peptide features...", flush=True)
df = pd.read_csv(INPUT_FILE)

df = df.dropna(subset=["peptide_sequence"]).copy()
df["peptide_sequence"] = df["peptide_sequence"].astype(str)

print("Rows loaded:", len(df), flush=True)

required_columns = [
    "length",
    "molecular_weight",
    "gravy_hydrophobicity",
    "hydrophobic_fraction",
    "aromatic_fraction",
    "positive_fraction",
    "negative_fraction",
    "polar_fraction",
    "has_proline",
    "has_aromatic_residue",
    "is_short_bioactive_range",
]

missing = [col for col in required_columns if col not in df.columns]
if missing:
    raise ValueError(f"Missing columns from peptide_features.csv: {missing}")

print("Calculating bioactivity scores...", flush=True)

# Length: many food-derived bioactive peptides are short
df["length_score"] = df["length"].apply(
    lambda x: 1.0 if 2 <= x <= 10 else 0.6 if 11 <= x <= 15 else 0.3
)

# Molecular weight: smaller peptides are more practical candidate peptides
df["molecular_weight_score"] = df["molecular_weight"].apply(
    lambda x: 1.0 if x <= 1500 else 0.7 if x <= 2500 else 0.3
)

# Hydrophobicity: moderate hydrophobicity is often useful, very extreme values are penalised
df["hydrophobicity_score"] = df["hydrophobic_fraction"].apply(
    lambda x: ideal_range_score(x, 0.30, 0.75)
)

# Aromatic residues are often useful for antioxidant / interaction potential
df["aromatic_score"] = df["aromatic_fraction"].apply(
    lambda x: min(x / 0.25, 1.0)
)

# Proline-rich peptides are often relevant in food bioactive peptide literature
df["proline_score"] = df["has_proline"]

# Approximate charge balance
df["estimated_net_charge"] = (
    df["positive_fraction"] * df["length"]
    - df["negative_fraction"] * df["length"]
)

df["charge_score"] = df["estimated_net_charge"].apply(
    lambda x: 1.0 if -1 <= x <= 2 else 0.6 if -3 <= x <= 4 else 0.3
)

# Polar fraction: moderate polarity is useful
df["polarity_score"] = df["polar_fraction"].apply(
    lambda x: ideal_range_score(x, 0.10, 0.50)
)

# Final weighted score
df["bioactivity_score"] = (
    0.25 * df["length_score"]
    + 0.15 * df["molecular_weight_score"]
    + 0.20 * df["hydrophobicity_score"]
    + 0.15 * df["aromatic_score"]
    + 0.10 * df["proline_score"]
    + 0.10 * df["charge_score"]
    + 0.05 * df["polarity_score"]
)

df["bioactivity_priority"] = df["bioactivity_score"].apply(classify_score)

df = df.sort_values("bioactivity_score", ascending=False)

df.to_csv(OUTPUT_FULL, index=False)
df.head(500).to_csv(OUTPUT_TOP, index=False)

print("Done!", flush=True)
print(f"Saved full scored file: {OUTPUT_FULL}", flush=True)
print(f"Saved top ranked file: {OUTPUT_TOP}", flush=True)

print("\nTop candidates:")
print(
    df[
        [
            "peptide_sequence",
            "food_source",
            "protein_group",
            "digestion_method",
            "length",
            "molecular_weight",
            "bioactivity_score",
            "bioactivity_priority",
        ]
    ].head(10)
)