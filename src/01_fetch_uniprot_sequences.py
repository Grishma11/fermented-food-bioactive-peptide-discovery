import time
from pathlib import Path

import pandas as pd
import requests


RAW_DIR = Path("data/raw")
PROCESSED_DIR = Path("data/processed")

INPUT_FILE = RAW_DIR / "food_protein_queries.csv"
OUTPUT_FILE = PROCESSED_DIR / "food_protein_sequences.csv"

UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"


def search_uniprot(query, size=5):
    """
    Search UniProtKB and return protein sequence records as a dataframe.
    """
    params = {
            "query": query,
        "format": "tsv",
        "fields": "accession,id,protein_name,organism_name,length,sequence",
        "size": size,
    }

    response = requests.get(UNIPROT_SEARCH_URL, params=params, timeout=30)
    response.raise_for_status()

    text = response.text.strip()

    if not text:
        return pd.DataFrame()

    lines = text.split("\n")

    if len(lines) <= 1:
        return pd.DataFrame()

    header = lines[0].split("\t")
    rows = [line.split("\t") for line in lines[1:]]

    return pd.DataFrame(rows, columns=header)


def main():
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)

    if not INPUT_FILE.exists():
        raise FileNotFoundError(
            f"Cannot find {INPUT_FILE}. Make sure food_protein_queries.csv is inside data/raw."
        )

    query_df = pd.read_csv(INPUT_FILE)

    all_records = []

    for _, row in query_df.iterrows():
        food_source = row["food_source"]
        protein_group = row["protein_group"]
        query_organism = row["organism"]
        uniprot_query = row["uniprot_query"]

        print(f"Searching UniProt: {food_source} | {protein_group}")

        try:
            result_df = search_uniprot(uniprot_query, size=5)

            if result_df.empty:
                print(f"  No results found for: {protein_group}")
                continue

            result_df["food_source"] = food_source
            result_df["protein_group"] = protein_group
            result_df["query_organism"] = query_organism
            result_df["uniprot_query"] = uniprot_query

            all_records.append(result_df)

            time.sleep(1)

        except Exception as error:
            print(f"  Error for {protein_group}: {error}")

    if not all_records:
        print("No protein records were collected.")
        return

    final_df = pd.concat(all_records, ignore_index=True)

    final_df = final_df.rename(
        columns={
            "Entry": "uniprot_accession",
            "Entry Name": "entry_name",
            "Protein names": "protein_name",
            "Organism": "organism",
            "Length": "protein_length",
            "Sequence": "protein_sequence",
        }
    )

    final_df.to_csv(OUTPUT_FILE, index=False)

    print("\nDone.")
    print(f"Saved file: {OUTPUT_FILE}")
    print(f"Number of protein records collected: {len(final_df)}")
    print(final_df.head())


if __name__ == "__main__":
    main()