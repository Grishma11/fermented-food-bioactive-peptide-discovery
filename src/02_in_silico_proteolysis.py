from pathlib import Path
import pandas as pd


PROCESSED_DIR = Path("data/processed")

INPUT_FILE = PROCESSED_DIR / "food_protein_sequences_cleaned.csv"
OUTPUT_FILE = PROCESSED_DIR / "generated_peptides.csv"
SUMMARY_FILE = PROCESSED_DIR / "proteolysis_summary.csv"


def clean_sequence(sequence):
    """
    Remove spaces and keep only standard amino acid letters.
    """
    valid_aa = set("ACDEFGHIKLMNPQRSTVWY")
    sequence = str(sequence).upper().replace(" ", "")
    return "".join([aa for aa in sequence if aa in valid_aa])


def trypsin_like_digest(sequence):
    """
    Trypsin-like cleavage:
    cuts after K or R unless followed by P.
    This is a digestion-inspired model, useful for peptide generation.
    """
    peptides = []
    start = 0

    for i in range(len(sequence) - 1):
        current_aa = sequence[i]
        next_aa = sequence[i + 1]

        if current_aa in ["K", "R"] and next_aa != "P":
            peptide = sequence[start:i + 1]
            peptides.append(peptide)
            start = i + 1

    if start < len(sequence):
        peptides.append(sequence[start:])

    return peptides


def chymotrypsin_like_digest(sequence):
    """
    Chymotrypsin-like cleavage:
    cuts after aromatic/hydrophobic amino acids F, W, Y, L unless followed by P.
    """
    peptides = []
    start = 0

    for i in range(len(sequence) - 1):
        current_aa = sequence[i]
        next_aa = sequence[i + 1]

        if current_aa in ["F", "W", "Y", "L"] and next_aa != "P":
            peptide = sequence[start:i + 1]
            peptides.append(peptide)
            start = i + 1

    if start < len(sequence):
        peptides.append(sequence[start:])

    return peptides


def pepsin_like_digest(sequence):
    """
    Simplified pepsin-like cleavage:
    cuts before F, L, W, Y.
    This is only a simplified educational model.
    """
    peptides = []
    start = 0

    for i in range(1, len(sequence)):
        if sequence[i] in ["F", "L", "W", "Y"]:
            peptide = sequence[start:i]
            peptides.append(peptide)
            start = i

    if start < len(sequence):
        peptides.append(sequence[start:])

    return peptides


def broad_microbial_proteolysis(sequence, window_min=2, window_max=12):
    """
    Simplified fermentation-inspired peptide generation.

    Real microbial fermentation involves many proteases and peptidases.
    Here, we generate overlapping short peptides as a broad screening library.
    This is not a mechanistic fermentation model; it is a candidate generation step.
    """
    peptides = []

    for peptide_length in range(window_min, window_max + 1):
        for start in range(0, len(sequence) - peptide_length + 1):
            peptide = sequence[start:start + peptide_length]
            peptides.append(peptide)

    return peptides


def filter_peptides(peptides, min_len=2, max_len=20):
    """
    Keep small peptides relevant for bioactive peptide screening.
    """
    clean_peptides = []

    for peptide in peptides:
        peptide = clean_sequence(peptide)

        if min_len <= len(peptide) <= max_len:
            clean_peptides.append(peptide)

    return clean_peptides


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Could not find {INPUT_FILE}")

    protein_df = pd.read_csv(INPUT_FILE)

    peptide_records = []
    summary_records = []

    digestion_methods = {
        "trypsin_like": trypsin_like_digest,
        "chymotrypsin_like": chymotrypsin_like_digest,
        "pepsin_like": pepsin_like_digest,
        "broad_microbial_proteolysis": broad_microbial_proteolysis,
    }

    for _, row in protein_df.iterrows():
        protein_sequence = clean_sequence(row["protein_sequence"])

        for digestion_method, digestion_function in digestion_methods.items():
            generated_peptides = digestion_function(protein_sequence)
            generated_peptides = filter_peptides(generated_peptides)

            unique_peptides = sorted(set(generated_peptides))

            summary_records.append({
                "food_source": row["food_source"],
                "protein_group": row["protein_group"],
                "uniprot_accession": row["uniprot_accession"],
                "protein_name": row["protein_name"],
                "digestion_method": digestion_method,
                "protein_length": len(protein_sequence),
                "number_of_peptides": len(unique_peptides),
            })

            for peptide in unique_peptides:
                peptide_records.append({
                    "food_source": row["food_source"],
                    "protein_group": row["protein_group"],
                    "uniprot_accession": row["uniprot_accession"],
                    "entry_name": row["entry_name"],
                    "protein_name": row["protein_name"],
                    "organism": row["organism"],
                    "digestion_method": digestion_method,
                    "peptide_sequence": peptide,
                    "peptide_length": len(peptide),
                })

    peptide_df = pd.DataFrame(peptide_records)

    peptide_df = peptide_df.drop_duplicates(
        subset=[
            "food_source",
            "protein_group",
            "uniprot_accession",
            "digestion_method",
            "peptide_sequence",
        ]
    )

    summary_df = pd.DataFrame(summary_records)

    peptide_df.to_csv(OUTPUT_FILE, index=False)
    summary_df.to_csv(SUMMARY_FILE, index=False)

    print("In-silico proteolysis completed.")
    print(f"Protein records used: {len(protein_df)}")
    print(f"Total generated peptide records: {len(peptide_df)}")
    print(f"Saved peptide file: {OUTPUT_FILE}")
    print(f"Saved summary file: {SUMMARY_FILE}")

    print("\nPreview:")
    print(peptide_df.head(10))

    print("\nPeptide count by digestion method:")
    print(peptide_df["digestion_method"].value_counts())


if __name__ == "__main__":
    main()