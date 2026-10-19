import csv
from pathlib import Path

tsv_path = Path(__file__).resolve().parents[1] / 'data' / 'gwas-catalog-download-associations-v1.0-full.tsv'

with tsv_path.open(newline='', encoding='utf-8') as f:
    dict_reader = csv.DictReader(f)

    # Print only the tab-separated header row.
    print('\t'.join(dict_reader.fieldnames or []))