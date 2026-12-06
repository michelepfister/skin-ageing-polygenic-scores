from pathlib import Path

import pandas as pd

SUMMARY_PATH = Path(__file__).resolve().parent / "results" / "filtered_snp_summary.csv"


def main() -> None:
    df = pd.read_csv(SUMMARY_PATH)
    df = df.dropna(subset=["Disease/Trait", "SNP"]).copy()
    df["Disease/Trait"] = df["Disease/Trait"].str.strip()
    df["SNP"] = df["SNP"].str.strip()
    df = df[(df["Disease/Trait"] != "") & (df["SNP"] != "")]

    snp_counts = (
        df.groupby("Disease/Trait")["SNP"]
        .nunique()
        .reset_index(name="Number of SNPs")
        .sort_values(["Number of SNPs", "Disease/Trait"], ascending=[False, True])
        .reset_index(drop=True)
    )
    trait_width = (
        max(len("Disease/Trait"), int(snp_counts["Disease/Trait"].str.len().max()))
        if not snp_counts.empty
        else len("Disease/Trait")
    )

    print(f"{'No.':>4}  {'Disease/Trait':<{trait_width}}  {'Number of SNPs':>14}")
    for number, (trait, count) in enumerate(
        snp_counts.itertuples(index=False, name=None), start=1
    ):
        print(f"{number:>4}  {trait:<{trait_width}}  {count:>14}")


if __name__ == "__main__":
    main()
