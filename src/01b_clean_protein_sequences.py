from pathlib import Path
import pandas as pd


PROCESSED_DIR = Path("data/processed")

INPUT_FILE = PROCESSED_DIR / "food_protein_sequences.csv"
OUTPUT_FILE = PROCESSED_DIR / "food_protein_sequences_cleaned.csv"
REJECTED_FILE = PROCESSED_DIR / "rejected_protein_sequences.csv"


EXPECTED_KEYWORDS = {
    "casein": ["casein"],
    "glycinin": ["glycinin"],
    "beta-conglycinin": ["conglycinin"],
    "glutenin": ["glutenin"],
    "gliadin": ["gliadin"],
    "legumin": ["legumin"],
    "vicilin": ["vicilin"],
    "glutelin": ["glutelin"],
    "avenin": ["avenin"],
}


EXCLUDE_KEYWORDS = [
    "kinase",
    "receptor",
    "transcription",
    "ribosomal",
    "histone",
    "polymerase",
    "transferase",
    "synthetase",
    "hypothetical",
]


def contains_any(text, keywords):
    text = str(text).lower()
    return any(keyword.lower() in text for keyword in keywords)


def is_valid_food_protein(row):
    protein_group = str(row["protein_group"]).lower()
    protein_name = str(row["protein_name"]).lower()
    entry_name = str(row["entry_name"]).lower()

    combined_text = protein_name + " " + entry_name

    # For now, remove broad/generic protein group such as Chlorella "protein"
    # We will handle Chlorella separately later using specific target proteins.
    if protein_group not in EXPECTED_KEYWORDS:
        return False

    expected_terms = EXPECTED_KEYWORDS[protein_group]

    has_expected_keyword = contains_any(combined_text, expected_terms)
    has_excluded_keyword = contains_any(combined_text, EXCLUDE_KEYWORDS)

    return has_expected_keyword and not has_excluded_keyword


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Could not find {INPUT_FILE}")

    df = pd.read_csv(INPUT_FILE)

    df["curation_keep"] = df.apply(is_valid_food_protein, axis=1)

    cleaned_df = df[df["curation_keep"] == True].copy()
    rejected_df = df[df["curation_keep"] == False].copy()

    cleaned_df = cleaned_df.drop(columns=["curation_keep"])
    rejected_df = rejected_df.drop(columns=["curation_keep"])

    cleaned_df.to_csv(OUTPUT_FILE, index=False)
    rejected_df.to_csv(REJECTED_FILE, index=False)

    print("Protein curation completed.")
    print(f"Original protein records: {len(df)}")
    print(f"Cleaned protein records kept: {len(cleaned_df)}")
    print(f"Rejected protein records: {len(rejected_df)}")
    print(f"Saved cleaned file: {OUTPUT_FILE}")
    print(f"Saved rejected file: {REJECTED_FILE}")

    print("\nCleaned proteins:")
    print(cleaned_df[["food_source", "protein_group", "uniprot_accession", "entry_name", "protein_name"]])


if __name__ == "__main__":
    main()