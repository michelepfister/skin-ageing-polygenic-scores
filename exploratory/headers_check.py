import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FILTERED_SNPS_PATH = ROOT / "results" / "01_filtered_gwas_snps.tsv"
GWAS_CATALOG_PATH = ROOT / "data" / "gwas-catalog-download-associations-v1.0-full.tsv"
OUTPUT_PATH = Path(__file__).resolve().parent / "results" / "filtered_snp_summary.csv"
RSID_PATTERN = re.compile(r"rs\d+")


def extract_rsids(text: str) -> list[str]:
    return list(dict.fromkeys(RSID_PATTERN.findall(text or "")))


def main() -> None:
    with FILTERED_SNPS_PATH.open(newline="", encoding="utf-8") as filtered_file:
        filtered_snps = list(csv.DictReader(filtered_file, delimiter="\t"))

    selected = {
        (
            row["SNP"],
            row["DISEASE_TRAIT"],
            row["PUBMEDID"],
            row["STUDY"],
            row["STRONGEST_SNP_RISK_ALLELE"],
        ): row
        for row in filtered_snps
    }
    effects: dict[tuple[str, str, str, str, str], list[str]] = {
        association: [] for association in selected
    }

    with GWAS_CATALOG_PATH.open(newline="", encoding="utf-8") as catalog_file:
        catalog_reader = csv.DictReader(catalog_file, delimiter="\t")
        for row in catalog_reader:
            for snp in extract_rsids(row["SNPS"]):
                association = (
                    snp,
                    row["DISEASE/TRAIT"],
                    row["PUBMEDID"],
                    row["STUDY"],
                    row["STRONGEST SNP-RISK ALLELE"],
                )
                effect = row["OR or BETA"].strip()
                if association in effects and effect and effect not in effects[association]:
                    effects[association].append(effect)

    with OUTPUT_PATH.open("w", newline="", encoding="utf-8") as output_file:
        output = csv.writer(output_file, lineterminator="\n")
        output.writerow(["SNP", "GENE(S)", "Domain_Tag", "Disease/Trait", "OR or BETA"])
        for row in filtered_snps:
            output.writerow(
                [
                    row["SNP"],
                    row["GENE(S)"],
                    row["DOMAIN_TAGS"],
                    row["DISEASE_TRAIT"],
                    "; ".join(
                        effects[
                            (
                                row["SNP"],
                                row["DISEASE_TRAIT"],
                                row["PUBMEDID"],
                                row["STUDY"],
                                row["STRONGEST_SNP_RISK_ALLELE"],
                            )
                        ]
                    ),
                ]
            )


if __name__ == "__main__":
    main()
