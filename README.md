# Fermented Food Bioactive Peptide Discovery Pipeline

## Project overview

This project is a computational screening pipeline for identifying and prioritising potential bioactive peptides derived from fermented food proteins.

The workflow connects food protein sequence collection, protein curation, in-silico proteolysis, peptide feature engineering, bioactivity scoring, gut–brain-axis relevance scoring, and docking candidate preparation.

This project was developed as a proof-of-concept portfolio project for food proteomics, fermented foods, bioactive peptides, and computational food bioinformatics.

## Research context

Fermented foods can release peptides from food proteins through microbial and enzymatic proteolysis. Some food-derived peptides may show biological activities such as antioxidant, ACE-inhibitory, DPP-IV-inhibitory, anti-inflammatory, or sensory properties.

This project does not claim experimental validation of peptide bioactivity. Instead, it creates a computational prioritisation pipeline to identify candidate peptides for future laboratory validation.

## Project workflow

```text
Food protein sequence collection
        ↓
Protein sequence curation
        ↓
In-silico proteolysis / fermentation-inspired peptide generation
        ↓
Peptide feature engineering
        ↓
Bioactivity scoring
        ↓
Gut–brain-axis relevance scoring
        ↓
Docking candidate preparation
        ↓
Result visualisation
```

## Modules

### Module 1: Food protein sequence collection

Script:

```text
src/01_fetch_uniprot_sequences.py
```

This module collects food protein sequences from UniProt using predefined search terms.

Food protein groups included:

* Milk caseins
* Soy glycinin
* Soy beta-conglycinin
* Wheat glutenin
* Wheat gliadin
* Pea legumin
* Pea vicilin
* Oat avenin

Output:

```text
data/processed/food_protein_sequences.csv
```

### Module 1B: Protein sequence curation

Script:

```text
src/01b_clean_protein_sequences.py
```

This module removes irrelevant UniProt hits, such as enzymes or unrelated proteins that appear due to broad search terms.

Output:

```text
data/processed/food_protein_sequences_cleaned.csv
data/processed/rejected_protein_sequences.csv
```

### Module 2: In-silico proteolysis

Script:

```text
src/02_in_silico_proteolysis.py
```

This module generates peptide sequences using simplified digestion and fermentation-inspired proteolysis rules.

Proteolysis models included:

* Trypsin-like cleavage
* Chymotrypsin-like cleavage
* Pepsin-like cleavage
* Broad microbial proteolysis

Output:

```text
data/processed/generated_peptides.csv
data/processed/proteolysis_summary.csv
```

### Module 3: Peptide feature engineering

Script:

```text
src/03_peptide_feature_engineering.py
```

This module calculates peptide-level features, including:

* Peptide length
* Molecular weight
* Hydrophobicity
* Hydrophobic amino acid fraction
* Aromatic amino acid fraction
* Positive amino acid fraction
* Negative amino acid fraction
* Polar amino acid fraction
* Presence of proline
* Presence of aromatic residues
* Short bioactive peptide range flag

Output:

```text
data/processed/peptide_features.csv
```

Note: For memory efficiency, this proof-of-concept version processes a subset of generated peptides.

### Module 4: Bioactivity scoring

Script:

```text
src/04_bioactivity_scoring.py
```

This module ranks peptides using a heuristic bioactivity score based on physicochemical and sequence-derived features.

Output:

```text
results/scored_bioactive_peptides.csv
results/ranked_bioactive_peptides.csv
```

### Module 5: Gut–brain-axis relevance scoring

Script:

```text
src/05_gut_brain_axis_scoring.py
```

This module calculates proxy scores related to gut–brain-axis relevance.

The scoring considers:

* Antioxidant proxy score
* Anti-inflammatory proxy score
* DPP-IV relevance proxy score
* Neuropeptide-like proxy score
* Peptide stability proxy score

Output:

```text
results/gut_brain_scored_peptides.csv
results/gut_brain_candidate_peptides.csv
```

Important: These scores are computational prioritisation scores, not experimental evidence of gut–brain-axis activity.

### Module 6: Docking candidate preparation

Script:

```text
src/06_prepare_docking_candidates.py
```

This module prepares the top-ranked peptides for future molecular docking.

Output:

```text
results/docking/top_peptides_for_docking.csv
results/docking/top_peptides_for_docking.fasta
results/docking/docking_targets_template.csv
results/docking/docking_notes.txt
```

Potential docking targets include:

* ACE
* DPP-IV
* COX-2
* MAO-B

Docking is intended as a future structure-based prioritisation step, not as proof of biological activity.

### Module 7: Result visualisation

Script:

```text
src/07_visualize_results.py
```

This module generates lightweight SVG visualisations for GitHub and project presentation.

Output:

```text
results/figures/
```

Generated figures include:

* Peptide length distribution
* Peptides by food source
* Peptides by protein group
* Top bioactive peptide candidates
* Top gut–brain-axis candidate peptides
* Top docking candidates

## How to run the pipeline

From the main project folder, run:

```powershell
.\.venv\Scripts\python.exe -u src\01_fetch_uniprot_sequences.py
.\.venv\Scripts\python.exe -u src\01b_clean_protein_sequences.py
.\.venv\Scripts\python.exe -u src\02_in_silico_proteolysis.py
.\.venv\Scripts\python.exe -u src\03_peptide_feature_engineering.py
.\.venv\Scripts\python.exe -u src\04_bioactivity_scoring.py
.\.venv\Scripts\python.exe -u src\05_gut_brain_axis_scoring.py
.\.venv\Scripts\python.exe -u src\06_prepare_docking_candidates.py
.\.venv\Scripts\python.exe -u src\07_visualize_results.py
```

## Key outputs

```text
data/processed/food_protein_sequences_cleaned.csv
data/processed/generated_peptides.csv
data/processed/peptide_features.csv
results/ranked_bioactive_peptides.csv
results/gut_brain_candidate_peptides.csv
results/docking/top_peptides_for_docking.csv
results/docking/top_peptides_for_docking.fasta
results/figures/
```

## Scientific limitations

This project is a computational proof-of-concept. The scoring system is heuristic and based on sequence-derived physicochemical features. The predicted bioactivity and gut–brain-axis relevance scores should be interpreted as candidate prioritisation metrics only.

Experimental validation would be required using methods such as:

* LC-MS/MS peptide identification
* In vitro bioactivity assays
* Enzyme inhibition assays
* Cell-based anti-inflammatory assays
* Simulated gastrointestinal digestion
* Molecular docking and binding validation
* Microbiome or gut–brain-axis model systems

## Skills demonstrated

This project demonstrates:

* Food protein sequence retrieval
* Biological data curation
* In-silico proteolysis
* Peptide feature engineering
* Computational bioactivity scoring
* Gut–brain-axis candidate prioritisation
* Docking candidate preparation
* Lightweight data visualisation
* Python scripting for food bioinformatics

## Project positioning

This pipeline is designed as a portfolio project at the intersection of food science, fermentation, proteomics, bioactive peptides, and computational biology.

It is especially relevant for research areas involving fermented foods, functional peptides, alternative proteins, food proteomics, molecular characterisation, and gut–brain-axis modulation.
