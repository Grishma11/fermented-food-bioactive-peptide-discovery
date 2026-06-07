from pathlib import Path
import csv
from collections import Counter

print("Module 7 started: Ultra-light SVG visualisation", flush=True)

RESULTS_DIR = Path("results")
FIGURES_DIR = RESULTS_DIR / "figures"
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

PEPTIDE_FEATURES = Path("data/processed/peptide_features.csv")
BIOACTIVITY_FILE = RESULTS_DIR / "scored_bioactive_peptides.csv"
GUT_BRAIN_FILE = RESULTS_DIR / "gut_brain_scored_peptides.csv"
DOCKING_FILE = RESULTS_DIR / "docking/top_peptides_for_docking.csv"


def read_rows(path, max_rows=None):
    rows = []
    with open(path, newline="", encoding="utf-8") as file:
        reader = csv.DictReader(file)
        for i, row in enumerate(reader):
            if max_rows is not None and i >= max_rows:
                break
            rows.append(row)
    return rows


def make_bar_svg(items, title, output_file, width=950, bar_height=30):
    items = [(str(k), float(v)) for k, v in items if v is not None]
    items = sorted(items, key=lambda x: x[1])

    if not items:
        print(f"No data for {title}")
        return

    max_value = max(v for _, v in items)
    height = 90 + len(items) * bar_height

    svg = []
    svg.append(f'<svg width="{width}" height="{height}" xmlns="http://www.w3.org/2000/svg">')
    svg.append('<rect width="100%" height="100%" fill="white"/>')
    svg.append(f'<text x="30" y="35" font-size="22" font-family="Arial" font-weight="bold">{title}</text>')

    left_margin = 260
    chart_width = width - left_margin - 100
    y = 70

    for label, value in items:
        bar_width = 0 if max_value == 0 else (value / max_value) * chart_width
        safe_label = label.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")

        svg.append(f'<text x="30" y="{y + 17}" font-size="14" font-family="Arial">{safe_label}</text>')
        svg.append(f'<rect x="{left_margin}" y="{y}" width="{bar_width}" height="20" fill="#4C78A8"/>')
        svg.append(f'<text x="{left_margin + bar_width + 8}" y="{y + 16}" font-size="13" font-family="Arial">{value:.3g}</text>')

        y += bar_height

    svg.append("</svg>")

    with open(output_file, "w", encoding="utf-8") as file:
        file.write("\n".join(svg))


print("Reading lightweight data...", flush=True)

feature_rows = read_rows(PEPTIDE_FEATURES, max_rows=10000)
bio_rows = read_rows(BIOACTIVITY_FILE, max_rows=500)
gut_rows = read_rows(GUT_BRAIN_FILE, max_rows=500)
dock_rows = read_rows(DOCKING_FILE, max_rows=50)

print("Creating figures...", flush=True)

# 1. Peptide length distribution
length_counter = Counter()
for row in feature_rows:
    length = row.get("length", "")
    if length:
        length_counter[length] += 1

make_bar_svg(
    length_counter.items(),
    "Peptide length distribution",
    FIGURES_DIR / "01_peptide_length_distribution.svg"
)

# 2. Peptides by food source
food_counter = Counter()
for row in feature_rows:
    food = row.get("food_source", "unknown")
    food_counter[food] += 1

make_bar_svg(
    food_counter.items(),
    "Generated peptides by food source",
    FIGURES_DIR / "02_peptides_by_food_source.svg"
)

# 3. Peptides by protein group
protein_counter = Counter()
for row in feature_rows:
    protein = row.get("protein_group", "unknown")
    protein_counter[protein] += 1

make_bar_svg(
    protein_counter.items(),
    "Generated peptides by protein group",
    FIGURES_DIR / "03_peptides_by_protein_group.svg"
)

# 4. Top bioactive peptides
top_bio = []
for row in bio_rows[:15]:
    peptide = row.get("peptide_sequence", "unknown")
    score = float(row.get("bioactivity_score", 0))
    top_bio.append((peptide, score))

make_bar_svg(
    top_bio,
    "Top bioactive peptide candidates",
    FIGURES_DIR / "04_top_bioactive_peptides.svg"
)

# 5. Top gut-brain candidates
top_gut = []
for row in gut_rows[:15]:
    peptide = row.get("peptide_sequence", "unknown")
    score = float(row.get("gut_brain_relevance_score", 0))
    top_gut.append((peptide, score))

make_bar_svg(
    top_gut,
    "Top gut-brain-axis candidate peptides",
    FIGURES_DIR / "05_top_gut_brain_candidates.svg"
)

# 6. Top docking candidates
top_docking = []
for row in dock_rows[:20]:
    candidate = row.get("docking_candidate_id", "unknown")
    score = float(row.get("gut_brain_relevance_score", 0))
    top_docking.append((candidate, score))

make_bar_svg(
    top_docking,
    "Top docking candidates",
    FIGURES_DIR / "06_top_docking_candidates.svg"
)

print("Done!", flush=True)
print(f"Figures saved in: {FIGURES_DIR}", flush=True)

for file in sorted(FIGURES_DIR.glob("*.svg")):
    print(file)