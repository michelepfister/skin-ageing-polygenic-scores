"""Where does agreement come from? The published score inside and outside the SNP regions.

Two polygenic scores built from independent loci are expected to be uncorrelated across
people, so agreement between a domain score and a published score should come from the
genomic regions they share. This script tests that directly. For every benchmarked trait and
domain it splits the published score into

- a regional part: published variants within ``--window`` bp (default 500 kb) of any
  retained SNP of the domain score, rescored with the pipeline's own benchmark code
  (same harmonisation, reference samples and mean imputation);
- the remainder: the full published score minus the regional part (PLINK sums are additive),

and reports the Spearman correlation of the GWAS-weighted domain score with each part.

Checks: the regional run must reproduce the benchmark's weighted domain scores, and the
variants it uses must be exactly the used variants inside the windows in the original
benchmark audit (compared by variant key), so the two parts add up to the full score.

Needs the local published PGS files, the per-variant benchmark audits and PLINK 2 with the
1000 Genomes reference used by Step 11. Standalone post-processing: reads finished outputs
under ``results/scores`` and never writes there. It publishes a new directory (default
``results/regional_overlap``) with ``regional_overlap.tsv`` and ``manifest.json``.

Usage::

    python scripts/regional_overlap.py [--scores-root results/scores]
        [--output results/regional_overlap] [--window 500000] [--replace]
"""

from __future__ import annotations

import argparse
import bisect
import gzip
import importlib.util
import json
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from pipeline.pgs001897_benchmark import run_benchmark  # noqa: E402

_FIGURES = Path(__file__).with_name("thesis_figures.py")
_spec = importlib.util.spec_from_file_location("thesis_figures", _FIGURES)
figures = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(figures)

WINDOW_BP = 500_000
WEIGHTED_TOLERANCE = 1e-9
FIELDS = (
    "trait", "primary_domain", "published_pgs", "benchmark_path", "retained_snps", "window_bp",
    "retained_snps_in_published", "published_used_variants", "regional_used_variants",
    "regional_variant_share", "regional_vs_full_published_rho",
    "weighted_rho_full", "full_ci_low", "full_ci_high",
    "weighted_rho_regional", "regional_ci_low", "regional_ci_high",
    "weighted_rho_outside", "outside_ci_low", "outside_ci_high",
)


# --------------------------------------------------------------------------- windows

def _chrom(value: str) -> str:
    value = str(value).strip()
    return value[3:] if value.lower().startswith("chr") else value


def build_windows(variants: pd.DataFrame, window: int) -> dict[str, list[tuple[int, int]]]:
    """Merged [start, end] intervals per chromosome around the retained SNPs."""
    intervals: dict[str, list[tuple[int, int]]] = {}
    for chrom, position in zip(variants["chromosome"], variants["position"]):
        position = int(position)
        intervals.setdefault(_chrom(chrom), []).append((max(1, position - window), position + window))
    merged = {}
    for chrom, spans in intervals.items():
        spans.sort()
        out = [list(spans[0])]
        for start, end in spans[1:]:
            if start <= out[-1][1]:
                out[-1][1] = max(out[-1][1], end)
            else:
                out.append([start, end])
        merged[chrom] = [tuple(span) for span in out]
    return merged


def in_windows(chrom: str, position: str, windows: dict) -> bool:
    spans = windows.get(_chrom(chrom))
    if not spans or not str(position).isdigit():
        return False
    position = int(position)
    index = bisect.bisect_right(spans, (position, float("inf"))) - 1
    return index >= 0 and spans[index][0] <= position <= spans[index][1]


def filter_score_file(source: Path, destination: Path, windows: dict) -> int:
    """Write the published score file restricted to the windows; returns the kept row count."""
    header, rows, columns = [], [], None
    with gzip.open(source, "rt", encoding="utf-8", newline="") as handle:
        for line in handle:
            if columns is None:
                if line.startswith("#"):
                    header.append(line)
                    continue
                columns = line.rstrip("\n").split("\t")
                column_line = line
                chrom_at, pos_at = columns.index("hm_chr"), columns.index("hm_pos")
                continue
            fields = line.rstrip("\n").split("\t")
            if in_windows(fields[chrom_at], fields[pos_at], windows):
                rows.append(line)
    if columns is None:
        raise ValueError(f"{source}: no variant table")
    counts = [i for i, line in enumerate(header) if line.startswith("#variants_number=")]
    if len(counts) != 1:
        raise ValueError(f"{source}: expected one variants_number header line")
    header[counts[0]] = f"#variants_number={len(rows)}\n"
    with gzip.open(destination, "wt", encoding="utf-8", newline="") as handle:
        handle.writelines([*header, column_line, *rows])
    return len(rows)


def used_audit(folder: Path, inputs: dict[str, str] | None = None, root: Path | None = None) -> pd.DataFrame:
    """Variants a benchmark run used, from its per-variant audit file(s).

    Audit files are recorded as inputs when ``inputs`` and ``root`` are given.
    """
    files = sorted(folder.glob("variant_audit*.tsv*"))
    if not files:
        raise FileNotFoundError(f"{folder}: no benchmark variant audit")
    frames = []
    for path in files:
        if inputs is not None:
            inputs[path.relative_to(root).as_posix()] = figures._sha256(path)
        frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                            usecols=["hm_chr", "hm_pos", "variant_key", "reason"])
        frames.append(frame[frame["reason"] == "used"])
    used = pd.concat(frames, ignore_index=True)
    if used["variant_key"].duplicated().any():
        raise ValueError(f"{folder}: a variant is used more than once")
    return used


def check_regional_variants(expected: set[str], regional: set[str], label: str) -> None:
    """The regional run must use exactly the original run's variants inside the windows."""
    if expected != regional:
        raise ValueError(f"{label}: regional run differs from the original audit inside the windows "
                         f"({len(regional - expected)} extra, {len(expected - regional)} missing)")


# --------------------------------------------------------------------------- analysis

def _rho_ci(score, published, n):
    if np.unique(score).size < 2:
        return np.nan, np.nan, np.nan
    rho = figures.spearman(score, published)
    return (rho, *figures.fisher_ci(rho, n))


def compare(root: Path, path: str, domain: str, group: pd.DataFrame, window: int, work: Path,
            inputs: dict[str, str], provenance: dict) -> dict:
    label = f"{path} / {domain}"
    trait_folder = Path(path).parts[0]
    score_id = group["published_pgs"].iloc[0]
    benchmark = figures._read(root / path / "individual_scores.tsv", inputs, root)
    published_column = figures._published_column(benchmark, score_id)
    weighted_column = figures._study_column(benchmark, "weighted", domain)
    published = benchmark[published_column].to_numpy(float)
    weighted = benchmark[weighted_column].to_numpy(float)

    variants = figures._read(root / trait_folder / "13_standardized" / "eligible_variants.tsv", inputs, root,
                             text=True)
    variants = variants[variants["primary_domain"] == domain]
    windows = build_windows(variants, window)

    manifest = json.loads((root / path / "manifest.json").read_text())
    source = Path(manifest["score_path"])
    if figures._sha256(source) != manifest["score_sha256"]:
        raise ValueError(f"{label}: {source} differs from the file the benchmark scored")
    audit = used_audit(root / path, inputs, root)
    inside = np.array([in_windows(c, p, windows) for c, p in zip(audit["hm_chr"], audit["hm_pos"])], bool)
    expected_keys = set(audit.loc[inside, "variant_key"])
    expected_regional = len(expected_keys)
    retained_in_published = int(variants["variant_key"].isin(set(audit["variant_key"])).sum())

    folder = work / f"{trait_folder}-{domain}"
    folder.mkdir(parents=True)
    filtered = folder / f"{score_id}_hmPOS_GRCh38.txt.gz"
    filter_score_file(source, filtered, windows)
    meta = run_benchmark(root / trait_folder / "13_standardized", folder / "benchmark", score_id,
                         score_file=filtered)
    regional_keys = set(used_audit(folder / "benchmark")["variant_key"])
    check_regional_variants(expected_keys, regional_keys, label)
    if meta["used_variant_count"] != expected_regional:
        raise ValueError(f"{label}: regional run used {meta['used_variant_count']} variants, "
                         f"the original audit has {expected_regional} inside the windows")
    regional_frame = pd.read_csv(folder / "benchmark" / "individual_scores.tsv", sep="\t",
                                 dtype={"FID": str, "IID": str})
    regional_frame = benchmark[["FID", "IID"]].merge(regional_frame, on=["FID", "IID"], how="left",
                                                     validate="1:1")
    if not np.allclose(regional_frame[weighted_column], weighted, rtol=0, atol=WEIGHTED_TOLERANCE):
        raise ValueError(f"{label}: regional run does not reproduce the benchmark's weighted scores")
    regional = regional_frame[figures._published_column(regional_frame, score_id)].to_numpy(float)
    outside = published - regional
    provenance[label] = {"window_count": sum(len(v) for v in windows.values()),
                         "regional_score_file_rows": meta["published_variant_count"],
                         "plink_version": meta["plink_version"]}

    n = len(published)
    full = _rho_ci(weighted, published, n)
    if abs(full[0] - float(group.at["weighted", "spearman_rho"])) > 1e-12:
        raise ValueError(f"{label}: weighted rho differs from the pipeline value")
    regional_rho = _rho_ci(weighted, regional, n)
    outside_rho = _rho_ci(weighted, outside, n)
    return {
        "trait": group["trait"].iloc[0], "primary_domain": domain, "published_pgs": score_id,
        "benchmark_path": path, "retained_snps": len(variants), "window_bp": window,
        "retained_snps_in_published": retained_in_published,
        "published_used_variants": len(audit), "regional_used_variants": expected_regional,
        "regional_variant_share": expected_regional / len(audit),
        "regional_vs_full_published_rho": _rho_ci(regional, published, n)[0],
        "weighted_rho_full": full[0], "full_ci_low": full[1], "full_ci_high": full[2],
        "weighted_rho_regional": regional_rho[0], "regional_ci_low": regional_rho[1],
        "regional_ci_high": regional_rho[2],
        "weighted_rho_outside": outside_rho[0], "outside_ci_low": outside_rho[1],
        "outside_ci_high": outside_rho[2],
    }


def run(scores_root: Path, output: Path, window: int = WINDOW_BP, replace: bool = False) -> dict:
    root = scores_root.resolve(strict=True)
    output = output.resolve()
    if output == root or root in output.parents or output in root.parents:
        raise ValueError("The output directory must be outside the scores root")
    if output.exists():
        if not replace:
            raise FileExistsError(f"{output} exists; pass --replace to regenerate it")
        manifest = output / "manifest.json"
        if not manifest.is_file() or json.loads(manifest.read_text())["generator"] != Path(__file__).name:
            raise ValueError(f"{output} was not written by this script; refusing to replace it")
    if window <= 0:
        raise ValueError("The window must be a positive number of base pairs")
    inputs: dict[str, str] = {}
    provenance: dict = {}
    summary = figures._read(root / "benchmark_summary.tsv", inputs, root, text=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".regional-overlap-", dir=output.parent) as scratch:
        scratch = Path(scratch)
        rows = []
        for (path, domain), group in summary.groupby(["benchmark_path", "primary_domain"], sort=False):
            group = group[group["status"] == "defined"].set_index("method")
            if "weighted" not in group.index:
                continue
            print(f"Scoring the regional part of {path} / {domain}", flush=True)
            rows.append(compare(root, path, domain, group, window, scratch / "work", inputs, provenance))
        stage = scratch / "output"
        stage.mkdir()
        table = pd.DataFrame(rows, columns=FIELDS)
        table.to_csv(stage / "regional_overlap.tsv", sep="\t", index=False, lineterminator="\n",
                     float_format="%.6g")
        manifest = {
            "generator": Path(__file__).name,
            "question": "Does agreement with the published score come from the genomic regions "
                        "around the retained SNPs?",
            "window_bp": window,
            "regional_score": "published variants within the window of any retained SNP, rescored with "
                              "pipeline.pgs001897_benchmark.run_benchmark",
            "outside_score": "full published score minus the regional score",
            "scores_root": scores_root.as_posix(),
            "rho_ci_method": figures.FISHER_METHOD,
            "multiple_comparison_adjustment": "none",
            "regional_runs": provenance,
            "software": {"numpy": np.__version__, "pandas": pd.__version__},
            "inputs_sha256": dict(sorted(inputs.items())),
            "outputs_sha256": {"regional_overlap.tsv": figures._sha256(stage / "regional_overlap.tsv")},
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        if output.exists():
            shutil.rmtree(output)
        stage.rename(output)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--scores-root", type=Path, default=Path("results/scores"))
    parser.add_argument("--output", type=Path, default=Path("results/regional_overlap"))
    parser.add_argument("--window", type=int, default=WINDOW_BP, help="Base pairs on each side of a SNP")
    parser.add_argument("--replace", action="store_true",
                        help="Regenerate an output directory previously written by this script")
    args = parser.parse_args()
    manifest = run(args.scores_root, args.output, args.window, args.replace)
    print(f"Wrote {len(manifest['outputs_sha256']) + 1} files to {args.output}")


if __name__ == "__main__":
    main()
