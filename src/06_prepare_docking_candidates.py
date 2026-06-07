from pathlib import Path
import pandas as pd

print("Module 6 started: Preparing docking candidates", flush=True)

INPUT_FILE = Path("results/gut_brain_candidate_peptides.csv")

DOCKING_DIR = Path("results/docking")
DOCKING_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_CANDIDATES = DOCKING_DIR / "top_peptides_for_docking.csv"
OUTPUT_FASTA = DOCKING_DIR / "top_peptides_for_docking.fasta"
OUTPUT_TARGETS = DOCKING_DIR / "docking_targets_template.csv"
OUTPUT_README = DOCKING_DIR / "docking_notes.txt"

if not INPUT_FILE.exists():
    raise FileNotFoundError(f"Could not find {INPUT_FILE}. Run Module 5 first.")

print("Reading gut-brain candidate peptides...", flush=True)
df = pd.read_csv(INPUT_FILE)

df = df.dropna(subset=["peptide_sequence"]).copy()
df["peptide_sequence"] = df["peptide_sequence"].astype(str)

df = df.drop_duplicates(subset=["peptide_sequence"]).copy()

top_df = df.sort_values("gut_brain_relevance_score", ascending=False).head(20).copy()

top_df["docking_candidate_id"] = [
    f"PEP_{i+1:03d}" for i in range(len(top_df))
]

columns_to_keep = [
    "docking_candidate_id",
    "peptide_sequence",
    "food_source",
    "protein_group",
    "digestion_method",
    "bioactivity_score",
    "gut_brain_relevance_score",
    "gut_brain_candidate_class",
]

available_columns = [col for col in columns_to_keep if col in top_df.columns]
top_df[available_columns].to_csv(OUTPUT_CANDIDATES, index=False)

with open(OUTPUT_FASTA, "w") as fasta_file:
    for _, row in top_df.iterrows():
        fasta_file.write(
            f">{row['docking_candidate_id']}|{row['food_source']}|{row['protein_group']}|score={row['gut_brain_relevance_score']:.3f}\n"
        )
        fasta_file.write(f"{row['peptide_sequence']}\n")

targets = pd.DataFrame(
    [
        {
            "target_name": "ACE",
            "biological_relevance": "ACE-inhibitory peptides; cardiovascular and metabolic relevance",
            "structure_source": "PDB or AlphaFold DB",
            "structure_id": "to_be_filled",
            "notes": "Use if focusing on ACE-inhibitory food peptides",
        },
        {
            "target_name": "DPP-IV",
            "biological_relevance": "Gut hormone metabolism; glucose regulation relevance",
            "structure_source": "PDB or AlphaFold DB",
            "structure_id": "to_be_filled",
            "notes": "Useful for gut-brain/metabolic angle",
        },
        {
            "target_name": "COX-2",
            "biological_relevance": "Inflammation-related target",
            "structure_source": "PDB or AlphaFold DB",
            "structure_id": "to_be_filled",
            "notes": "Use for anti-inflammatory prioritisation",
        },
        {
            "target_name": "MAO-B",
            "biological_relevance": "Neuroactive metabolism; advanced gut-brain relevance",
            "structure_source": "PDB or AlphaFold DB",
            "structure_id": "to_be_filled",
            "notes": "Use carefully; more advanced interpretation required",
        },
    ]
)

targets.to_csv(OUTPUT_TARGETS, index=False)

with open(OUTPUT_README, "w") as f:
    f.write("Docking preparation notes\n")
    f.write("=========================\n\n")
    f.write("This folder contains top peptide candidates selected for future molecular docking.\n")
    f.write("Docking should be treated as a preliminary structure-based prioritisation step.\n")
    f.write("It is not proof of biological activity.\n\n")
    f.write("Suggested workflow:\n")
    f.write("1. Select target protein structure from PDB or AlphaFold DB.\n")
    f.write("2. Prepare receptor structure.\n")
    f.write("3. Generate peptide 3D structures.\n")
    f.write("4. Dock top peptides using AutoDock Vina or another docking tool.\n")
    f.write("5. Rank peptides by binding energy and interaction pattern.\n")
    f.write("6. Discuss limitations clearly.\n")

print("Done!", flush=True)
print(f"Saved docking candidates: {OUTPUT_CANDIDATES}", flush=True)
print(f"Saved peptide FASTA: {OUTPUT_FASTA}", flush=True)
print(f"Saved docking target template: {OUTPUT_TARGETS}", flush=True)
print(f"Saved notes: {OUTPUT_README}", flush=True)

print("\nTop docking candidates:")
print(top_df[available_columns].head(10))
