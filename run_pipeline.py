#!/usr/bin/env python3
"""Run the domain-specific SNP prioritisation and polygenic scoring workflow for skin ageing.

Candidate SNPs for the eight biological domains of skin ageing are selected
from the GWAS Catalog, annotated with biological evidence and ranked within
their domain. The ranking feeds two products: the domain candidate panel
(Steps 8-9) and, on request, trait-specific polygenic scores (Steps 10-13).

Candidate selection and prioritisation:
    1. filter_gwas_catalog     candidate SNPs matching a domain's genes and trait keywords
    2. skin_expression         skin expression evidence (Human Protein Atlas)
    3. eQTL_pQTL               eQTL (GTEx) and pQTL (deCODE) evidence
    4. literature_evidence     literature evidence (PubMed)
    5. pathway_evidence        pathway evidence (Reactome)
    6. snp_priority_score      weighted priority score and priority tiers
    7. domain_ranking          within-domain rank and percentile

Domain candidate panel:
    8. ld_clumping             within-domain LD clumping in order of biological rank
    9. final_candidate_panel   final candidate panel and audit

Trait-specific polygenic scores (opt-in, run once per trait):
    10. gwas_effects           curated effects from the trait's discovery GWAS
    11. score_eligibility      reference samples and eligible variants
    12. paired_scores          raw scores with effect-size and equal weights
                               (biological weighting with --biological-evidence)
    13. score_standardization  standardised scores, sensitivity tables and score figures

Steps 2-5 each read the Step 1 candidates, Step 6 combines their results,
and Step 10 starts from the Step 7 ranking. Steps 1-9 write TSV files to
``results/``; Steps 10-13 write to new checkpoint directories. Use
``--start-from`` / ``--stop-after`` to run a subset of steps; by default the
run stops after Step 9.

Example:
    python run_pipeline.py
    python run_pipeline.py --start-from 3 --stop-after 3
"""
from __future__ import annotations

import argparse
import time
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.domain_ranking import rank_snps_within_domain
from pipeline.eQTL_pQTL import build_eqtl_pqtl_table
from pipeline.filter_gwas_catalog import filter_gwas_domains
from pipeline.final_candidate_panel import run_final_candidate_panel
from pipeline.gwas_effects import run_gwas_effects
from pipeline.ld_clumping import run_ld_clumping
from pipeline.literature_evidence import score_literature_evidence
from pipeline.paired_scores import run_paired_scores
from pipeline.pathway_evidence import score_pathway_evidence
from pipeline.pgs001897_benchmark import run_benchmark, run_pgs001897_benchmark
from pipeline.score_eligibility import run_score_eligibility
from pipeline.score_standardization import run_score_standardization
from pipeline.skin_expression import score_skin_expression
from pipeline.snp_priority_score import calculate_snp_priority_scores
from pipeline.utils import ensure_parent_dir, get_logger, read_snp_table

logger = get_logger("run_pipeline")

STEPS = {
    1: "Filter GWAS Catalog",
    2: "Skin expression evidence",
    3: "Combined eQTL/pQTL evidence",
    4: "Literature evidence",
    5: "Pathway evidence",
    6: "SNP priority score and ranking",
    7: "Within-domain ranking and percentiles",
    8: "Within-domain LD clumping",
    9: "Final candidate panel and audit",
    10: "Curate phenotype-specific GWAS effects",
    11: "Freeze shared samples and eligible score variants",
    12: "Calculate paired raw genetic scores",
    13: "Standardize paired scores and generate thesis figures",
}


def _write(df: pd.DataFrame, path) -> None:
    ensure_parent_dir(path)
    df.to_csv(path, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(df), path)


def _validate_range(
    start_from, stop_after, score_config, effects_output, effects_input, eligibility_output,
    eligibility_input, scores_output, scores_input=None, standardization_output=None,
    pgs001897_output=None, pgs001937_output=None,
):
    if start_from not in STEPS or stop_after not in STEPS or start_from > stop_after:
        raise ValueError(f"Expected 1 <= start_from <= stop_after <= {max(STEPS)}")
    if start_from <= 10 <= stop_after:
        if effects_output is None:
            raise ValueError("Step 10 requires --effects-output")
        if score_config is None and stop_after > 10:
            raise ValueError("Continuing past Step 10 requires a study JSON via --score-config")
        if score_config is not None and not score_config.is_file():
            raise ValueError(
                f"Step 10 cannot find a settings file at '{score_config}'. "
                "Pass the path to your chosen study's JSON settings file with --score-config."
            )
    if start_from <= 11 <= stop_after:
        if eligibility_output is None:
            raise ValueError("Step 11 requires --eligibility-output")
        if start_from == 11 and not effects_input:
            raise ValueError("Starting at Step 11 requires at least one --effects-input")
        if start_from <= 10 and effects_input:
            raise ValueError("Use --effects-input only when starting at Step 11")
        if effects_output is not None and eligibility_output.resolve() == effects_output.resolve():
            raise ValueError("Steps 10 and 11 require separate output directories")
    if start_from <= 12 <= stop_after:
        if scores_output is None:
            raise ValueError("Step 12 requires --scores-output")
        if start_from == 12 and eligibility_input is None:
            raise ValueError("Starting at Step 12 requires --eligibility-input")
        if start_from <= 11 and eligibility_input is not None:
            raise ValueError("Use --eligibility-input only when starting at Step 12")
        checkpoint = (eligibility_input or eligibility_output).resolve()
        destination = scores_output.resolve()
        if destination.is_relative_to(checkpoint) or checkpoint.is_relative_to(destination):
            raise ValueError("Steps 11 and 12 require separate, non-nested directories")
        if scores_output.exists() or scores_output.is_symlink():
            raise FileExistsError(f"Use a new Step 12 output directory: {scores_output}")
    if stop_after == 13:
        if standardization_output is None:
            raise ValueError("Step 13 requires --standardization-output")
        if start_from == 13 and scores_input is None:
            raise ValueError("Starting at Step 13 requires --scores-input")
        if start_from <= 12 and scores_input is not None:
            raise ValueError("Use --scores-input only when starting at Step 13")
        destination = standardization_output.resolve()
        for path in (scores_input or scores_output, eligibility_input or eligibility_output, effects_output,
                     *(effects_input or [])):
            if path is not None and (destination.is_relative_to(path.resolve())
                                     or path.resolve().is_relative_to(destination)):
                raise ValueError("Step 13 requires separate, non-nested checkpoint and output directories")
        if standardization_output.exists() or standardization_output.is_symlink():
            raise FileExistsError(f"Use a new Step 13 output directory: {standardization_output}")
    if pgs001897_output is not None and pgs001937_output is not None:
        raise ValueError("Select one published PGS benchmark per run")
    for score_id, output in (("PGS001897", pgs001897_output), ("PGS001937", pgs001937_output)):
        if output is None:
            continue
        if stop_after != 13:
            raise ValueError(f"--{score_id.lower()}-output requires Step 13")
        if output.exists() or output.is_symlink():
            raise FileExistsError(f"Use a new {score_id} benchmark directory: {output}")
        destination = output.resolve()
        for path in (effects_output, eligibility_output, eligibility_input, scores_output, scores_input,
                     standardization_output, *(effects_input or [])):
            if path is not None and (destination.is_relative_to(path.resolve())
                                     or path.resolve().is_relative_to(destination)):
                raise ValueError(f"{score_id} requires a separate, non-nested output directory")


def run(
    start_from: int = 1,
    stop_after: int = 9,
    use_cache: bool = True,
    domain_names: list[str] | None = None,
    score_config: Path | None = None,
    effects_output: Path | None = None,
    effects_input: list[Path] | None = None,
    eligibility_output: Path | None = None,
    eligibility_config: Path | None = None,
    eligibility_input: Path | None = None,
    scores_output: Path | None = None,
    scores_input: Path | None = None,
    standardization_output: Path | None = None,
    pgs001897_output: Path | None = None,
    pgs001937_output: Path | None = None,
    biological_evidence: tuple[Path, Path] | None = None,
) -> None:
    _validate_range(
        start_from, stop_after, score_config, effects_output, effects_input,
        eligibility_output, eligibility_input, scores_output, scores_input,
        standardization_output, pgs001897_output, pgs001937_output,
    )
    if biological_evidence is not None and not start_from <= 12 <= stop_after:
        raise ValueError("--biological-evidence requires Step 12")
    for step, description in STEPS.items():
        if step < start_from or step > stop_after:
            continue
        logger.info("=== Step %d: %s ===", step, description)
        started = time.time()

        if step == 1:
            paths = (config.GWAS_CATALOG_FILE, config.STEP1_OUTPUT, config.STEP1_ASSOCIATIONS,
                     config.STEP1_MULTI_SNP_ASSOCIATIONS)
            if len({path.resolve() for path in paths}) != len(paths):
                raise ValueError(
                    "GWAS Catalog, SNP table, association ledger and multi-SNP table paths must be distinct"
                )
            result = filter_gwas_domains(
                domain_names=domain_names, ledger_path=config.STEP1_ASSOCIATIONS,
                multi_snp_path=config.STEP1_MULTI_SNP_ASSOCIATIONS,
            )
            _write(result, config.STEP1_OUTPUT)

        elif step == 2:
            filtered_snps = read_snp_table(config.STEP1_OUTPUT)
            result = score_skin_expression(filtered_snps)
            _write(result, config.STEP2_OUTPUT)

        elif step == 3:
            filtered_snps = read_snp_table(config.STEP1_OUTPUT)
            result = build_eqtl_pqtl_table(filtered_snps)
            _write(result, config.STEP3_OUTPUT)

        elif step == 4:
            filtered_snps = read_snp_table(config.STEP1_OUTPUT)
            result = score_literature_evidence(filtered_snps, use_cache=use_cache)
            _write(result, config.STEP4_OUTPUT)

        elif step == 5:
            filtered_snps = read_snp_table(config.STEP1_OUTPUT)
            result = score_pathway_evidence(filtered_snps, use_cache=use_cache)
            _write(result, config.STEP5_OUTPUT)

        elif step == 6:
            eqtl_pqtl_evidence = read_snp_table(config.STEP3_OUTPUT)
            skin_expression = pd.read_csv(config.STEP2_OUTPUT, sep="\t")
            literature_evidence = pd.read_csv(config.STEP4_OUTPUT, sep="\t")
            pathway_evidence = pd.read_csv(config.STEP5_OUTPUT, sep="\t")
            result = calculate_snp_priority_scores(
                eqtl_pqtl_evidence, skin_expression, literature_evidence, pathway_evidence
            )
            _write(result, config.STEP6_OUTPUT)

        elif step == 7:
            final_scores = read_snp_table(config.STEP6_OUTPUT)
            result = rank_snps_within_domain(final_scores)
            _write(result, config.STEP7_OUTPUT)

        elif step == 8:
            run_ld_clumping()

        elif step == 9:
            run_final_candidate_panel()

        elif step == 10:
            metadata = run_gwas_effects(
                config.STEP7_OUTPUT, config.STEP1_ASSOCIATIONS, config.GWAS_CATALOG_FILE,
                config.STEP1_OUTPUT, effects_output, score_config,
            )
            logger.info("Step 10 status: %s", metadata["status"])

        elif step == 11:
            metadata = run_score_eligibility(
                config.STEP7_OUTPUT, effects_input or [effects_output],
                eligibility_output, eligibility_config,
            )
            logger.info("Step 11 status: %s", metadata["status"])

        elif step == 12:
            score_options = {"biological_evidence": biological_evidence} if biological_evidence else {}
            metadata = run_paired_scores(
                eligibility_input or eligibility_output, scores_output, **score_options,
            )
            if metadata["status"] == "no_eligible_models" and stop_after == 12:
                raise RuntimeError(
                    f"Step 12: no eligible models ({metadata['step11_status']}). See {scores_output}."
                )
            logger.info("Step 12 status: %s", metadata["status"])

        elif step == 13:
            metadata = run_score_standardization(
                scores_input or scores_output, standardization_output,
                eligibility_input or eligibility_output,
            )
            if metadata["status"] == "no_standardized_models":
                raise RuntimeError(f"Step 13: no standardized models. See {standardization_output}.")
            logger.info("Step 13 status: %s", metadata["status"])
            if pgs001897_output is not None:
                benchmark = run_pgs001897_benchmark(standardization_output, pgs001897_output)
                logger.info("PGS001897 used %d of %d published variants",
                            benchmark["used_variant_count"], benchmark["published_variant_count"])
            elif pgs001937_output is not None:
                benchmark = run_benchmark(standardization_output, pgs001937_output, "PGS001937")
                logger.info("PGS001937 used %d of %d published variants",
                            benchmark["used_variant_count"], benchmark["published_variant_count"])

        logger.info("Step %d finished in %.1fs", step, time.time() - started)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--domains",
        nargs="+",
        choices=list(config.BIOLOGICAL_DOMAINS),
        default=list(config.DEFAULT_DOMAIN_NAMES),
        help="Biological domain(s) for Step 1 (default: all longevity domains)",
    )
    parser.add_argument(
        "--start-from", type=int, default=1, choices=STEPS, help="First step to run"
    )
    parser.add_argument(
        "--stop-after", type=int, default=9, choices=STEPS, help="Last step to run (default: 9)"
    )
    parser.add_argument(
        "--no-cache",
        action="store_true",
        help="Disable local PubMed/UniProt caches and re-query the APIs",
    )
    parser.add_argument("--score-config", type=Path,
                        help="Study settings JSON for Step 10 curation. Omit for a Step 10 coverage audit.")
    parser.add_argument("--effects-output", type=Path, help="New directory for Step 10 outputs")
    parser.add_argument("--effects-input", type=Path, action="append",
                        help="Curated Step 10 directory (repeatable when starting at Step 11)")
    parser.add_argument("--eligibility-output", type=Path, help="New directory for Step 11 outputs")
    parser.add_argument("--eligibility-config", type=Path, help="Optional Step 11 reference and QC settings")
    parser.add_argument("--eligibility-input", type=Path, help="Frozen Step 11 checkpoint for Step 12 or 13")
    parser.add_argument("--scores-output", type=Path, help="New directory for Step 12 raw scores")
    parser.add_argument("--scores-input", type=Path, help="Raw score checkpoint when starting at Step 13")
    parser.add_argument("--standardization-output", type=Path, help="New directory for Step 13 reports")
    parser.add_argument("--pgs001897-output", type=Path,
                        help="Opt in to the PGS001897 benchmark after Step 13")
    parser.add_argument("--pgs001937-output", type=Path,
                        help="Opt in to the PGS001937 benchmark after Step 13")
    parser.add_argument("--biological-evidence", nargs=2, type=Path, metavar=("STEP7", "SKIN_EXPRESSION"),
                        help="Opt in to biological weighting using the Step 7 and skin-expression tables")
    args = parser.parse_args()

    try:
        _validate_range(
            args.start_from, args.stop_after, args.score_config, args.effects_output,
            args.effects_input, args.eligibility_output, args.eligibility_input, args.scores_output,
            args.scores_input, args.standardization_output, args.pgs001897_output, args.pgs001937_output,
        )
    except (ValueError, FileExistsError) as exc:
        parser.error(str(exc))

    run(
        start_from=args.start_from,
        stop_after=args.stop_after,
        use_cache=not args.no_cache,
        domain_names=args.domains,
        score_config=args.score_config,
        effects_output=args.effects_output,
        effects_input=args.effects_input,
        eligibility_output=args.eligibility_output,
        eligibility_config=args.eligibility_config,
        eligibility_input=args.eligibility_input,
        scores_output=args.scores_output,
        scores_input=args.scores_input,
        standardization_output=args.standardization_output,
        pgs001897_output=args.pgs001897_output,
        pgs001937_output=args.pgs001937_output,
        biological_evidence=tuple(args.biological_evidence) if args.biological_evidence is not None else None,
    )


if __name__ == "__main__":
    main()
