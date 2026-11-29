#!/usr/bin/env python3
"""Run the full skin-aging and longevity SNP prioritization pipeline end to end.

Executes, in order, every step described in the Methods section:

    1. filter_gwas_catalog  (2.1)
    2. skin_expression      (2.2)
    3. eQTL_pQTL            (2.3)
    4. literature_evidence  (2.4a)
    5. pathway_evidence     (2.4b)
    6. snp_priority_score          (2.5)
    7. domain_ranking      (within-primary-domain rank / percentile)
    8. ld_clumping
    9. final_candidate_panel
    10. gwas_effects         (opt-in, one documented discovery analysis)

Each step reads the previous step's output (or a raw database file) and
writes a TSV file to ``results/``. Use ``--start-from`` / ``--stop-after`` to
run a subset of steps (e.g. while iterating on one step during development).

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
from pipeline.pathway_evidence import score_pathway_evidence
from pipeline.skin_expression import score_skin_expression
from pipeline.snp_priority_score import calculate_snp_priority_scores
from pipeline.utils import ensure_parent_dir, get_logger, read_snp_table

logger = get_logger("run_pipeline")

STEPS = {
    1: "Filter GWAS Catalog (2.1)",
    2: "Skin expression evidence (2.2)",
    3: "Combined eQTL/pQTL evidence (2.3)",
    4: "Literature evidence (2.4a)",
    5: "Pathway evidence (2.4b)",
    6: "SNP priority score and ranking (2.5)",
    7: "Within-domain ranking and percentiles",
    8: "Within-domain LD clumping",
    9: "Final candidate panel and audit",
    10: "Curate phenotype-specific GWAS effects",
}


def _write(df: pd.DataFrame, path) -> None:
    ensure_parent_dir(path)
    df.to_csv(path, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(df), path)


def run(
    start_from: int = 1,
    stop_after: int = 9,
    use_cache: bool = True,
    domain_names: list[str] | None = None,
    score_config: Path | None = None,
    effects_output: Path | None = None,
) -> None:
    if start_from not in STEPS or stop_after not in STEPS or start_from > stop_after:
        raise ValueError(f"Expected 1 <= start_from <= stop_after <= {max(STEPS)}")
    if stop_after == 10 and (score_config is None or effects_output is None):
        raise ValueError("Step 10 requires both --score-config and --effects-output")
    for step, description in STEPS.items():
        if step < start_from or step > stop_after:
            continue
        logger.info("=== Step %d: %s ===", step, description)
        started = time.time()

        if step == 1:
            paths = (config.GWAS_CATALOG_FILE, config.STEP1_OUTPUT, config.STEP1_ASSOCIATIONS)
            if len({path.resolve() for path in paths}) != len(paths):
                raise ValueError("GWAS Catalog, SNP table and association ledger paths must be distinct")
            result = filter_gwas_domains(domain_names=domain_names, ledger_path=config.STEP1_ASSOCIATIONS)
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
    parser.add_argument("--score-config", type=Path, help="Step 10 discovery analysis settings")
    parser.add_argument("--effects-output", type=Path, help="New directory for Step 10 outputs")
    args = parser.parse_args()

    if args.start_from > args.stop_after:
        parser.error("--start-from must be <= --stop-after")
    if args.stop_after == 10 and (args.score_config is None or args.effects_output is None):
        parser.error("Step 10 requires both --score-config and --effects-output")

    run(
        start_from=args.start_from,
        stop_after=args.stop_after,
        use_cache=not args.no_cache,
        domain_names=args.domains,
        score_config=args.score_config,
        effects_output=args.effects_output,
    )


if __name__ == "__main__":
    main()
