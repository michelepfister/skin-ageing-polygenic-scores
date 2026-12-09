"""Run the Haworth perceived-youthfulness comparison in a fresh output directory."""

from __future__ import annotations

import argparse
from pathlib import Path

from pipeline import config
from pipeline.gwas_effects import run_gwas_effects
from pipeline.paired_scores import run_paired_scores
from pipeline.perceived_age_source import CHAIN_SHA256, prepare_source, read_rows, write_json
from pipeline.score_eligibility import _tsv, run_score_eligibility
from pipeline.score_standardization import run_score_standardization


def run_panel(panel, candidates, rows, root, reference, frozen=None):
    folder = root / panel
    folder.mkdir()
    effects, eligibility, raw, standard = (folder / name for name in (
        "10_effects", "11_eligibility", "12_raw_scores", "13_standardized"))
    run_gwas_effects(candidates, config.STEP1_ASSOCIATIONS, config.GWAS_CATALOG_FILE,
                     config.STEP1_OUTPUT, effects, root / "study.json")
    mapped = {r["SNP"]: r for r in rows if not r["reason"]}
    overrides = []
    for effect in read_rows(effects / "verified_effects.tsv"):
        snp = effect["SNP"]
        if snp in mapped:
            row = mapped[snp]
            overrides.append(dict(
                analysis_id=effect["analysis_id"], SNP=snp, scientific_key=effect["scientific_key"],
                target_build="GRCh38", chromosome=row["chromosome"], position=row["position"],
                effect_allele=row["effect_allele"], other_allele=row["other_allele"],
                verification_evidence=f"UCSC {CHAIN_SHA256}, strand {row['strand']}, "
                f"PVAR {row['variant_key']}, Haworth data row {row['source_row']}"))
    _tsv(folder / "remap.tsv", ("analysis_id", "SNP", "scientific_key", "target_build", "chromosome",
                               "position",
                               "effect_allele", "other_allele", "verification_evidence"), overrides)
    settings = dict(reference_prefix=str(reference), reference_build="GRCh38", ld_r2=0.2, ld_window_kb=500,
                    harmonisation="remap.tsv", sample_call_rate=0.95, variant_call_rate=0.98)
    if frozen:
        # The primary pool has already determined person-level eligibility for both panels.
        settings.update(reference_samples=str(frozen), scoring_samples=str(frozen), sample_call_rate=0.0)
    write_json(folder / "eligibility.json", settings)
    run_score_eligibility(candidates, [effects], eligibility, folder / "eligibility.json")
    run_paired_scores(eligibility, raw, (candidates, config.STEP2_OUTPUT))
    run_score_standardization(raw, standard, eligibility)


def run(source, chain, reference, output):
    paths = {"step7": config.STEP7_OUTPUT, "step9": config.STEP9_OUTPUT}
    panels = {}
    for label, path in paths.items():
        records = read_rows(path)
        panels[label] = {r["SNP"]: r for r in records}
        if len(records) != len(panels[label]):
            raise ValueError(f"Duplicate SNP in {label}")
    for snp, row in panels["step9"].items():
        prior = panels["step7"].get(snp)
        if prior is None or any(row.get(k) != v for k, v in prior.items()):
            raise ValueError(f"Step 9 is inconsistent with Step 7 at {snp}")
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    # Checkpoints contain absolute paths. Keep them at their final location and publish
    # the completion manifest last, so an interrupted run is distinguishable.
    reference = reference.absolute()
    print("Extracting GWAS effects and verifying GRCh38 mappings", flush=True)
    rows, pool, manifest = prepare_source(source.resolve(), chain, reference, panels, output)
    frozen = None
    for panel, candidates in paths.items():
        print(f"Running Steps 10–13 for {panel}", flush=True)
        run_panel(panel, candidates, rows, output, reference, frozen)
        frozen = output / "step7/11_eligibility/reference_samples.tsv"
    print("Building the benchmark and comparing rankings", flush=True)
    from pipeline.perceived_age_comparison import compare

    compare(output, reference, rows, pool, manifest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--chain", type=Path, required=True)
    parser.add_argument("--reference-prefix", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run(args.summary, args.chain, args.reference_prefix, args.output)


if __name__ == "__main__":
    main()
