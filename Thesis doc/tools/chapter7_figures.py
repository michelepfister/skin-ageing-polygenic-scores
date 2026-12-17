"""Draw Figures 7.1-7.7 of the thesis from the stored results.

Reads only files under results/ and writes PDF, PNG and SVG files to
Thesis doc/figures/. No analysis is rerun. Run from the repository root:

    python3 "Thesis doc/tools/chapter7_figures.py"

Figures 7.1-7.3 and 7.7 redraw the figures of scripts/thesis_figures.py,
scripts/scoring_comparison.py and scripts/biological_sensitivity.py from their
stored tables, with the thesis terminology and with the two shared-discovery
comparisons (IL-6, LOX-1) shown separately; those scripts and their outputs are
left unchanged. Figures are 15 cm wide, the width the Word filter gives them,
so font sizes are as printed.
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results"
OUT = ROOT / "Thesis doc" / "figures"
WIDTH = 15 / 2.54  # inches

INK, SECONDARY_INK, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, RED, GREEN, NAVY = "#257de0", "#ec4647", "#008a17", "#0e3d7e"

DOMAINS = [  # Step 9 panel size, largest first; the two empty domains last
    "genomic_stability", "pigmentation", "oxidative_stress", "inflammation",
    "mitochondrial_function", "extracellular_matrix", "cellular_senescence",
    "barrier_epidermal_maintenance",
]
DOMAIN_LABELS = {
    "genomic_stability": "Genomic stability",
    "pigmentation": "Pigmentation",
    "oxidative_stress": "Oxidative stress",
    "inflammation": "Inflammation",
    "mitochondrial_function": "Mitochondrial function",
    "extracellular_matrix": "Extracellular matrix",
    "cellular_senescence": "Cellular senescence",
    "barrier_epidermal_maintenance": "Barrier and epidermal\nmaintenance",
}
TRAIT_LABELS = {
    "Skin color": "Skin colour",
    "Ease of skin tanning": "Ease of tanning",
    "Hand grip strength (mean of both)": "Hand grip strength",
}
SHARED_DISCOVERY = {"IL-6 protein levels", "LOX-1 protein levels"}
METHODS = [  # key, label, colour, marker: as in Figure 7.2 of scripts/thesis_figures.py
    ("weighted", "GWAS-weighted", BLUE, "o"),
    ("equal", "Equal-weighted", "#f47230", "s"),
    ("biological", "Biologically weighted", "#00b894", "D"),
]
STAGES = [  # column, label, colour: one-hue ramp of scripts/thesis_figures.py
    ("candidates", "Prioritised candidates in the domain", "#84b9f3"),
    ("verified", "Verified GWAS effect", "#338ced"),
    ("qc_passing", "Passed allele and genotype checks", "#1b64be"),
    ("retained_snps", "Retained after LD clumping (scored)", NAVY),
]
DEFAULT_INCREMENT = 0.1


def trait_label(trait: str) -> str:
    return TRAIT_LABELS.get(trait, trait)


def comparison_label(trait: str, domain: str, snps=None) -> str:
    text = f"{trait_label(trait)}\n{DOMAIN_LABELS[domain].replace(chr(10), ' ').lower()}"
    return text if snps is None else f"{text} · {int(snps)} SNPs"


def split_groups(groups: dict, rho) -> tuple[list, list]:
    """Primary and shared-discovery comparisons, each by descending GWAS-weighted rho."""
    keys = sorted(groups, key=lambda k: -rho(groups[k]))
    return ([k for k in keys if k[0] not in SHARED_DISCOVERY],
            [k for k in keys if k[0] in SHARED_DISCOVERY])


def read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def style() -> None:
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8, "axes.edgecolor": AXIS, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": SECONDARY_INK, "ytick.color": INK, "xtick.labelcolor": SECONDARY_INK,
        "pdf.fonttype": 42, "svg.fonttype": "none", "hatch.color": "#d9d9d9",
    })


def finish(ax) -> None:
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(AXIS)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def save(fig: Figure, stem: str) -> None:
    fig.savefig(OUT / f"{stem}.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / f"{stem}.png", dpi=300, metadata={"Software": None})
    fig.savefig(OUT / f"{stem}.svg", metadata={"Date": None})
    print("wrote", stem)


def interval(ax, y, est, low, high, color, marker, filled=True, dashed=False) -> None:
    ax.plot([low, high], [y, y], color=color, linewidth=1.8, solid_capstyle="round",
            linestyle=(0, (3, 1.5)) if dashed else "-", zorder=2)
    ax.scatter(est, y, s=34, marker=marker, zorder=3, linewidth=1.3,
               color=color if filled else "white", edgecolor="white" if filled else color)


# --------------------------------------------------------------------------- Figure 7.4

def figure_7_4() -> None:
    rows = read(RESULTS / "regional_overlap" / "regional_overlap.tsv")
    for row in rows:
        for key in row:
            if key.startswith(("weighted_rho", "full_", "regional_", "outside_")):
                row[key] = float(row[key])
    primary = sorted((r for r in rows if r["trait"] not in SHARED_DISCOVERY),
                     key=lambda r: -r["weighted_rho_full"])
    shared = sorted((r for r in rows if r["trait"] in SHARED_DISCOVERY),
                    key=lambda r: -r["weighted_rho_full"])
    ordered = primary + shared
    gap = 0.9  # extra space before the shared-discovery group
    ys = [i for i in range(len(primary))] + [len(primary) + gap + i for i in range(len(shared))]

    components = [  # (prefix, label, colour, marker, offset)
        ("full", "Complete published score", BLUE, "o", -0.22),
        ("regional", "Within ±500 kb of the retained SNPs", RED, "s", 0.0),
        ("outside", "Remaining published variants", GREEN, "^", 0.22),
    ]
    fig = Figure(figsize=(WIDTH, 0.56 * len(ordered) + 1.5), layout="constrained")
    ax = fig.subplots()
    for y, row in zip(ys, ordered):
        for prefix, _, color, marker, offset in components:
            est = row["weighted_rho_full"] if prefix == "full" else row[f"weighted_rho_{prefix}"]
            interval(ax, y + offset, est, row[f"{prefix}_ci_low"], row[f"{prefix}_ci_high"],
                     color, marker)
        share = float(row["regional_variant_share"]) * 100
        ax.text(1.02, y, f"{share:.2f}%", transform=ax.get_yaxis_transform(), ha="left",
                va="center", color=SECONDARY_INK, fontsize=7.5)
    ax.text(1.02, -0.62, "Variants in\nwindows", transform=ax.get_yaxis_transform(), ha="left",
            va="bottom", color=SECONDARY_INK, fontsize=7, linespacing=1.1)
    divider = len(primary) - 0.5 + gap / 2
    ax.axhline(divider, color=AXIS, linewidth=0.8, linestyle=(0, (2, 2)))
    ax.text(-0.335, divider + 0.08, "Shared discovery data", transform=ax.get_yaxis_transform(),
            ha="left", va="top", fontsize=7.5, style="italic", color=SECONDARY_INK)

    def label(row):
        trait = TRAIT_LABELS.get(row["trait"], row["trait"])
        domain = DOMAIN_LABELS[row["primary_domain"]].replace("\n", " ").lower()
        return f"{trait}\n{domain} · {int(row['retained_snps'])} SNPs"

    ax.axvline(0, color=SECONDARY_INK, linewidth=0.9, zorder=1)
    ax.set_yticks(ys, [label(r) for r in ordered])
    ax.set_ylim(ys[-1] + 0.5, -1.15)
    ax.set_xlabel("Spearman ρ between the GWAS-weighted score and each component (95% CI)")
    finish(ax)
    handles = [Line2D([], [], color=c, marker=m, markersize=6, markeredgewidth=0, linewidth=1.8,
                      label=lab) for _, lab, c, m, _ in components]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, frameon=False,
              handlelength=2.0, borderaxespad=0.3, fontsize=7.5)
    save(fig, "Figure_7_4_Regional_decomposition")


# --------------------------------------------------------------------------- Figure 7.5

LAYERS = [  # column, label; ordered by the number of supported panel SNPs
    ("LITERATURE_SCORE", "Literature"),
    ("PATHWAY_SCORE", "Pathway"),
    ("SKIN_EXPRESSION_SCORE", "Skin\nexpression"),
    ("EQTL_SCORE", "eQTL"),
    ("PQTL_SCORE", "pQTL"),
]


def positive(value: str) -> bool:
    return value not in ("", "NA") and float(value) > 0


def figure_7_5() -> None:
    panel = read(RESULTS / "09_final_candidate_panel.tsv")
    groups = [(DOMAIN_LABELS[d], [r for r in panel if r["PRIMARY_DOMAIN"] == d]) for d in DOMAINS]
    groups.append(("All domains", panel))
    cmap = LinearSegmentedColormap.from_list("blues", ["#eef5fd", "#84b9f3", BLUE, NAVY])

    fig = Figure(figsize=(WIDTH, 4.3), layout="constrained")
    ax = fig.subplots()
    n_rows = len(groups)
    for i, (name, rows) in enumerate(groups):
        y = i + (0.35 if name == "All domains" else 0)
        if not rows:
            ax.add_patch(matplotlib.patches.Rectangle(
                (-0.5, y - 0.5), len(LAYERS), 1, facecolor="#f4f4f4", edgecolor="white",
                linewidth=2, hatch="////", zorder=1))
            ax.text((len(LAYERS) - 1) / 2, y, "No candidates", ha="center", va="center",
                    color=SECONDARY_INK, fontsize=7.5, zorder=2,
                    bbox={"facecolor": "#f4f4f4", "edgecolor": "none", "pad": 1.5})
            continue
        for j, (column, _) in enumerate(LAYERS):
            count = sum(positive(r[column]) for r in rows)
            share = count / len(rows)
            ax.add_patch(matplotlib.patches.Rectangle(
                (j - 0.5, y - 0.5), 1, 1, facecolor=cmap(share), edgecolor="white", linewidth=2))
            ax.text(j, y, f"{share * 100:.0f}%\n{count}/{len(rows)}", ha="center", va="center",
                    fontsize=7, linespacing=1.15, color="white" if share > 0.55 else INK)
    labels = [f"{name.replace(chr(10), ' ')}  ({len(rows)} SNPs)" if rows else
              name.replace("\n", " ") for name, rows in groups]
    ax.set_yticks([i + (0.35 if n == "All domains" else 0) for i, (n, _) in enumerate(groups)],
                  labels)
    ax.set_xticks(range(len(LAYERS)), [label for _, label in LAYERS])
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    ax.set_xlim(-0.5, len(LAYERS) - 0.5)
    ax.set_ylim(n_rows - 0.5 + 0.35, -0.5)
    for side in ax.spines.values():
        side.set_visible(False)
    sm = matplotlib.cm.ScalarMappable(cmap=cmap, norm=matplotlib.colors.Normalize(0, 100))
    bar = fig.colorbar(sm, ax=ax, shrink=0.6, aspect=18, pad=0.02)
    bar.set_label("Panel SNPs with positive evidence (%)", fontsize=7.5)
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=7, length=0)
    save(fig, "Figure_7_5_Evidence_by_domain")


# --------------------------------------------------------------------------- Figure 7.6

def figure_7_6() -> None:
    rows = [r for r in read(RESULTS / "scores" / "perceived_age" / "agreement.tsv")
            if r["method"] == "weighted"]
    index = {(r["panel"], r["domain"], r["benchmark"]): r for r in rows}
    panels = [("step7", "Step 7 ranking"), ("step9", "Step 9 panel")]
    fig = Figure(figsize=(WIDTH, 3.9), layout="constrained")
    axes = fig.subplots(1, 2, sharey=True)
    for ax, (panel, title) in zip(axes, panels):
        for y, domain in enumerate(DOMAINS):
            full = index[(panel, domain, "full")]
            if full["status"] != "defined":
                ax.text(0.0, y, "No candidates", ha="center", va="center", color=SECONDARY_INK,
                        fontsize=7, bbox={"facecolor": "white", "edgecolor": "none", "pad": 1})
                continue
            removed = index[(panel, domain, "overlap_removed")]
            for row, offset, filled in ((full, -0.17, True), (removed, 0.17, False)):
                interval(ax, y + offset, float(row["rho"]), float(row["rho_ci_low"]),
                         float(row["rho_ci_high"]), BLUE if filled else NAVY, "o",
                         filled=filled, dashed=not filled)
            note = f"{full['domain_snps']} SNPs"
            if removed["benchmark_snps"] != full["benchmark_snps"]:
                note += f"\n{removed['benchmark_snps']} leads"
            ax.text(1.0, y, note, transform=ax.get_yaxis_transform(), ha="right", va="center",
                    color=SECONDARY_INK, fontsize=6.5, linespacing=1.1)
        ax.axvline(0, color=SECONDARY_INK, linewidth=0.9, zorder=1)
        ax.set_title(title, fontsize=8, loc="left", fontweight="bold")
        ax.set_xlim(-0.14, 0.27)
        ax.set_xticks([-0.1, 0, 0.1, 0.2])
        finish(ax)
    axes[0].set_yticks(range(len(DOMAINS)), [DOMAIN_LABELS[d] for d in DOMAINS])
    axes[0].set_ylim(len(DOMAINS) - 0.5, -0.6)
    fig.supxlabel("Spearman ρ between the GWAS-weighted domain score and the perceived-age "
                  "comparison score (95% CI)", fontsize=7.5)
    handles = [
        Line2D([], [], color=BLUE, marker="o", markersize=6, markeredgewidth=0, linewidth=1.8,
               label="All 177 leads"),
        Line2D([], [], color=NAVY, marker="o", markersize=6, markerfacecolor="white",
               markeredgewidth=1.3, linewidth=1.8, linestyle=(0, (3, 1.5)),
               label="After removing overlapping leads"),
    ]
    fig.legend(handles=handles, loc="outside upper left", ncol=2, frameon=False, fontsize=7.5,
               handlelength=2.4)
    save(fig, "Figure_7_6_Perceived_age")


# --------------------------------------------------------------------------- Figures 7.1 and 7.2

def benchmark_groups() -> dict:
    groups: dict = {}
    for row in read(RESULTS / "thesis_figures" / "benchmark_summary_ci.tsv"):
        if row["status"] == "defined":
            groups.setdefault((row["trait"], row["primary_domain"]), {})[row["method"]] = row
    return groups


def row_positions(primary: list, shared: list, gap: float) -> list[float]:
    return [float(i) for i in range(len(primary))] + [len(primary) + gap + i for i in range(len(shared))]


def shared_divider(ax, n_primary: int, gap: float, x_label: float) -> None:
    divider = n_primary - 0.5 + gap / 2
    ax.axhline(divider, color=AXIS, linewidth=0.8, linestyle=(0, (2, 2)))
    ax.text(x_label, divider + 0.08, "Shared discovery data", transform=ax.get_yaxis_transform(),
            ha="left", va="top", fontsize=7.5, style="italic", color=SECONDARY_INK)


def figure_7_1() -> None:
    groups = benchmark_groups()
    primary, shared = split_groups(groups, lambda g: float(g["weighted"]["spearman_rho"]))
    keys, gap = primary + shared, 0.8
    ys = row_positions(primary, shared, gap)
    largest = max(int(groups[k]["weighted"]["candidates"]) for k in keys)
    fig = Figure(figsize=(WIDTH, 0.45 * len(keys) + 1.6), layout="constrained")
    ax = fig.subplots()
    for y, key in zip(ys, keys):
        row = groups[key]["weighted"]
        counts = [int(row[column]) for column, _, _ in STAGES]
        if counts != sorted(counts, reverse=True):
            raise ValueError(f"SNP counts must not increase through the stages: {key} {counts}")
        ends = counts[::-1]
        starts = [0, *ends[:-1]]
        for (_, _, color), start, end in zip(STAGES[::-1], starts, ends):
            if end > start:
                ax.barh(y, end - start, left=start, height=0.56, color=color, edgecolor="white",
                        linewidth=1.2)
        ax.text(counts[0] + largest * 0.015, y, f"{counts[-1]} of {counts[0]} scored", va="center",
                ha="left", color=SECONDARY_INK, fontsize=7.5)
    shared_divider(ax, len(primary), gap, -0.42)
    ax.set_yticks(ys, [comparison_label(*k) for k in keys])
    ax.set_ylim(ys[-1] + 0.5, -0.6)
    ax.set_xlim(0, largest * 1.25)
    ax.set_xlabel("Number of SNPs")
    finish(ax)
    from matplotlib.patches import Patch
    handles = [Patch(color=color, label=label) for _, label, color in STAGES]
    handles = [handles[0], handles[2], handles[1], handles[3]]  # stage order row by row
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, frameon=False,
              borderaxespad=0.3, fontsize=7.5)
    save(fig, "Figure_7_1_SNP_selection_funnel")


def figure_7_2() -> None:
    groups = benchmark_groups()
    primary, shared = split_groups(groups, lambda g: float(g["weighted"]["spearman_rho"]))
    keys, gap = primary + shared, 0.8
    ys = row_positions(primary, shared, gap)
    offsets = {"weighted": -0.24, "equal": 0.0, "biological": 0.24}
    fig = Figure(figsize=(WIDTH, 0.62 * len(keys) + 1.3), layout="constrained")
    ax = fig.subplots()
    for y, key in zip(ys, keys):
        for method, _, color, marker in METHODS:
            row = groups[key][method]
            interval(ax, y + offsets[method], float(row["spearman_rho"]), float(row["rho_ci_low"]),
                     float(row["rho_ci_high"]), color, marker)
    shared_divider(ax, len(primary), gap, -0.42)
    ax.axvline(0, color=SECONDARY_INK, linewidth=0.9, zorder=1)
    ax.set_yticks(ys, [comparison_label(k[0], k[1], groups[k]["weighted"]["retained_snps"])
                       for k in keys])
    ax.set_ylim(ys[-1] + 0.5, -0.55)
    ax.set_xlabel("Spearman ρ with the published polygenic score (95% CI)")
    finish(ax)
    handles = [Line2D([], [], color=c, marker=m, markersize=6, markeredgewidth=0, linewidth=1.8,
                      label=lab) for _, lab, c, m in METHODS]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, frameon=False,
              handlelength=2.0, borderaxespad=0.3, fontsize=7.5)
    save(fig, "Figure_7_2_Benchmark_agreement")


# --------------------------------------------------------------------------- Figures 7.3 and 7.7

def small_multiples(groups: dict, rho, draw, xlabel: str, ylabel: str, stem: str) -> None:
    """Primary comparisons in a 3-column grid, the shared-discovery ones in a row below."""
    primary, shared = split_groups(groups, rho)
    columns = 3
    primary_rows = -(-len(primary) // columns)
    fig = Figure(figsize=(WIDTH, 1.55 * (primary_rows + 1) + 1.0), layout="constrained")
    top, bottom = fig.subfigures(2, 1, height_ratios=[primary_rows, 1.25])
    sections = [(top, primary, primary_rows), (bottom, shared, 1)]
    for subfig, keys, rows in sections:
        axes = subfig.subplots(rows, columns, squeeze=False)
        for ax, key in zip(axes.flat, keys):
            draw(ax, groups[key])
            ax.set_title(comparison_label(key[0], key[1], groups[key][0]["retained_snps"]),
                         fontsize=7.5, loc="left")
            ax.tick_params(axis="y", labelsize=7, length=0)
            ax.tick_params(axis="x", length=0, labelsize=7)
            for side in ("top", "right", "left"):
                ax.spines[side].set_visible(False)
            ax.spines["bottom"].set_color(AXIS)
            ax.grid(axis="y", color=GRID, linewidth=0.8)
            ax.set_axisbelow(True)
        for ax in list(axes.flat)[len(keys):]:
            ax.set_visible(False)
    bottom.suptitle("Shared discovery data", x=0.0, ha="left", fontsize=7.5, style="italic",
                    color=SECONDARY_INK)
    fig.supxlabel(xlabel, fontsize=7.5)
    fig.supylabel(ylabel, fontsize=7.5)
    save(fig, stem)


def figure_7_3() -> None:
    from matplotlib.ticker import FixedLocator, NullLocator

    groups: dict = {}
    for row in read(RESULTS / "scoring_comparison" / "top_k_agreement.tsv"):
        groups.setdefault((row["trait"], row["primary_domain"]), []).append(row)
    for rows in groups.values():
        rows.sort(key=lambda r: int(r["snps_in_score"]))
    lows = [float(r["rho_ci_low"]) for rows in groups.values() for r in rows]
    highs = [float(r["rho_ci_high"]) for rows in groups.values() for r in rows]
    low, high = min(-0.15, min(lows) - 0.02), max(0.15, max(highs) + 0.02)

    def draw(ax, rows):
        x = [int(r["snps_in_score"]) for r in rows]
        ax.axhline(0, color=SECONDARY_INK, linewidth=0.9, zorder=1)
        if len(x) > 1:
            ax.fill_between(x, [float(r["rho_ci_low"]) for r in rows],
                            [float(r["rho_ci_high"]) for r in rows], color=BLUE, alpha=0.18,
                            linewidth=0, zorder=1)
        ax.plot(x, [float(r["spearman_rho"]) for r in rows], color=BLUE, linewidth=1.8, marker="o",
                markersize=4, markeredgecolor="white", markeredgewidth=0.9, zorder=3)
        ax.set_xscale("log")
        ax.set_xlim(0.8, max(max(x), 2) * 1.25)
        ticks = [k for k in (1, 2, 5, 10, 20) if k < max(x) * 0.8] + [max(x)]
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticklabels([str(t) for t in ticks])
        ax.set_ylim(low, high)

    small_multiples(groups, lambda rows: float(rows[-1]["spearman_rho"]), draw,
                    "SNPs in the GWAS-weighted score, strongest discovery p-value first "
                    "(last point = all retained SNPs)",
                    "Spearman ρ with the published polygenic score (95% CI)",
                    "Figure_7_3_Top_k_agreement")


def figure_7_7() -> None:
    from matplotlib.ticker import MaxNLocator

    groups: dict = {}
    for row in read(RESULTS / "biological_sensitivity" / "sensitivity.tsv"):
        groups.setdefault((row["trait"], row["primary_domain"]), []).append(row)
    for rows in groups.values():
        rows.sort(key=lambda r: float(r["increment"]))
    # Same y-span in every panel, centred on its GWAS-weighted rho, so slopes compare.
    half = max(0.05, 1.15 * max(abs(float(r[k])) for rows in groups.values() for r in rows
                                for k in ("delta_ci_low", "delta_ci_high")))

    def draw(ax, rows):
        x = [float(r["increment"]) for r in rows]
        centre = float(rows[0]["weighted_rho"])
        ax.axhline(centre, color=SECONDARY_INK, linewidth=0.9, linestyle=(0, (3, 2)), zorder=1)
        ax.axvline(DEFAULT_INCREMENT, color=AXIS, linewidth=0.9, linestyle=(0, (1, 2)), zorder=1)
        ax.fill_between(x, [centre + float(r["delta_ci_low"]) for r in rows],
                        [centre + float(r["delta_ci_high"]) for r in rows], color="#00b894",
                        alpha=0.18, linewidth=0, zorder=1)
        ax.plot(x, [float(r["spearman_rho"]) for r in rows], color="#00b894", linewidth=1.8,
                marker="o", markersize=4.5, markeredgecolor="white", markeredgewidth=0.9, zorder=3)
        ax.set_ylim(centre - half, centre + half)
        ticks = [v for v in x if v != DEFAULT_INCREMENT]  # 0.1 is marked by the dotted line
        ax.set_xticks(ticks, [f"{v:g}" for v in ticks])
        ax.yaxis.set_major_locator(MaxNLocator(4))

    small_multiples(groups, lambda rows: float(rows[0]["weighted_rho"]), draw,
                    "Increment per supported evidence layer (0 = GWAS-weighted score; "
                    "dotted line = default increment 0.10)",
                    "Spearman ρ with the published polygenic score",
                    "Figure_7_7_Biological_weighting_sensitivity")


if __name__ == "__main__":
    style()
    OUT.mkdir(exist_ok=True)
    figure_7_1()
    figure_7_2()
    figure_7_3()
    figure_7_4()
    figure_7_5()
    figure_7_6()
    figure_7_7()
