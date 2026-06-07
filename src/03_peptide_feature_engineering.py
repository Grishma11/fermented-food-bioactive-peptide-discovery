from pathlib import Path
import pandas as pd

print("Script started", flush=True)

INPUT_FILE = Path("data/processed/generated_peptides.csv")
OUTPUT_FILE = Path("data/processed/peptide_features.csv")

HYDROPHOBIC = set("AILMFWYV")
AROMATIC = set("FWY")
POSITIVE = set("KRH")
NEGATIVE = set("DE")
POLAR = set("STNQCY")

AA_MASS = {
    "A": 71.08, "R": 156.19, "N": 114.10, "D": 115.09, "C": 103.15,
    "E": 129.12, "Q": 128.13, "G": 57.05, "H": 137.14, "I": 113.16,
    "L": 113.16, "K": 128.17, "M": 131.19, "F": 147.18, "P": 97.12,
    "S": 87.08, "T": 101.11, "W": 186.21, "Y": 163.18, "V": 99.13
}

AA_HYDROPATHY = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2
}

def fraction(seq, aa_set):
    return sum(1 for aa in seq if aa in aa_set) / len(seq) if len(seq) > 0 else 0

def molecular_weight(seq):
    return sum(AA_MASS.get(aa, 0) for aa in seq) + 18.015

def gravy(seq):
    return sum(AA_HYDROPATHY.get(aa, 0) for aa in seq) / len(seq) if len(seq) > 0 else 0

print("Reading generated_peptides.csv...", flush=True)
df = pd.read_csv(INPUT_FILE, nrows=10000)

df = df.dropna(subset=["peptide_sequence"]).copy()
df["peptide_sequence"] = df["peptide_sequence"].astype(str)
df = df[df["peptide_sequence"].str.len() > 0].copy()

print("Rows loaded:", len(df), flush=True)

print("Calculating features...", flush=True)
df["length"] = df["peptide_sequence"].str.len()
df["molecular_weight"] = df["peptide_sequence"].apply(molecular_weight)
df["gravy_hydrophobicity"] = df["peptide_sequence"].apply(gravy)
df["hydrophobic_fraction"] = df["peptide_sequence"].apply(lambda x: fraction(x, HYDROPHOBIC))
df["aromatic_fraction"] = df["peptide_sequence"].apply(lambda x: fraction(x, AROMATIC))
df["positive_fraction"] = df["peptide_sequence"].apply(lambda x: fraction(x, POSITIVE))
df["negative_fraction"] = df["peptide_sequence"].apply(lambda x: fraction(x, NEGATIVE))
df["polar_fraction"] = df["peptide_sequence"].apply(lambda x: fraction(x, POLAR))
df["has_proline"] = df["peptide_sequence"].apply(lambda x: 1 if "P" in x else 0)
df["has_aromatic_residue"] = df["aromatic_fraction"].apply(lambda x: 1 if x > 0 else 0)
df["is_short_bioactive_range"] = df["length"].apply(lambda x: 1 if 2 <= x <= 10 else 0)

print("Saving output...", flush=True)
df.to_csv(OUTPUT_FILE, index=False)

print("Done!", flush=True)
print("Saved:", OUTPUT_FILE, flush=True)
print(df.head(5), flush=True)
