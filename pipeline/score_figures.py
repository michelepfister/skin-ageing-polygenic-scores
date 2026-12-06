"""Generate thesis figures from the rows published by Step 13."""

from collections import defaultdict
from textwrap import fill


def write_figures(output, selection, paired_models):
    from matplotlib.backends.backend_pdf import FigureCanvasPdf
    from matplotlib.figure import Figure

    output.mkdir()
    figures = []
    for model, rows in paired_models:
        fig = Figure(figsize=(6.3, 6.6), layout="constrained")
        FigureCanvasPdf(fig)
        ax = fig.subplots()
        normal = [row for row in rows if row["coverage_status"] != "fully_imputed"]
        imputed = [row for row in rows if row["coverage_status"] == "fully_imputed"]
        points = [
            ax.scatter([row["equal_z"] for row in subset], [row["weighted_z"] for row in subset],
                       marker=marker, color=color, alpha=0.55, label=label, s=25)
            for subset, marker, color, label in (
                (normal, "o", "#165f71", "At least one observed SNP"),
                (imputed, "x", "#9b4b24", "Fully imputed"),
            )
        ]
        if (sum(len(artist.get_offsets()) for artist in points) != model["sample_count"]
                or len(points[1].get_offsets()) != model["fully_imputed_count"]):
            raise ValueError("Scatterplot sample counts differ from the paired-score data")
        low = min(min(row["equal_z"], row["weighted_z"]) for row in rows)
        high = max(max(row["equal_z"], row["weighted_z"]) for row in rows)
        margin = (high - low) * 0.08
        limits = (low - margin, high + margin)
        ax.plot(limits, limits, "--", color="#58606b", linewidth=1, zorder=0)
        ax.set(xlim=limits, ylim=limits, aspect="equal",
               xlabel="Equal-weight z-score", ylabel="Weighted z-score")
        title = fill(f'{model["phenotype"]} · {model["primary_domain"].replace("_", " ")}', 55)
        unit = "SNP" if model["retained"] == 1 else "SNPs"
        caption = f'{len(rows)} people · {model["retained"]} {unit} · {len(imputed)} fully imputed'
        ax.set_title(f"{title}\n{caption}")
        ax.legend(loc="upper left", frameon=False)
        filename = f'paired_scores_{model["model_id"]}.pdf'
        fig.savefig(output / filename, metadata={"CreationDate": None})
        figures.append({"file": f"figures/{filename}", "kind": "paired_scores",
                        "model_id": model["model_id"], "sample_count": len(rows),
                        "fully_imputed_count": len(imputed), "retained": model["retained"]})

    analyses = defaultdict(list)
    for row in selection:
        analyses[row["analysis_id"]].append(row)
    for index, (analysis, rows) in enumerate(sorted(analyses.items()), 1):
        fig = Figure(figsize=(8, max(3.7, 1.7 + 1.2 * len(rows))), layout="constrained")
        FigureCanvasPdf(fig)
        ax = fig.subplots()
        positions = list(range(len(rows)))
        stages = (
            ("candidates", "Pre-clumping candidates", "#93a4af"),
            ("verified", "Verified effects", "#6596ae"),
            ("qc_passing", "Passed allele and genotype checks", "#377d89"),
            ("retained", "Retained after LD clumping", "#174e63"),
        )
        for offset, (field, label, color) in enumerate(stages):
            counts = [row[field] for row in rows]
            bars = ax.barh([position + (offset - 1.5) * 0.18 for position in positions],
                           counts, height=0.16, label=label, color=color)
            if [bar.get_width() for bar in bars] != counts:
                raise ValueError("SNP selection bars differ from the eligibility audit counts")
            ax.bar_label(bars, padding=3, fontsize=8)
        ax.set_yticks(positions, [row["primary_domain"].replace("_", " ") for row in rows])
        ax.invert_yaxis()
        ax.set(xlabel="Number of SNPs", title=fill(f'{rows[0]["phenotype"]} · {analysis}', 65),
               xlim=(0, max(1, 1.12 * max(row["candidates"] for row in rows))))
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, frameon=False)
        filename = f"snp_selection_{index:03d}.pdf"
        fig.savefig(output / filename, metadata={"CreationDate": None})
        figures.append({"file": f"figures/{filename}", "kind": "snp_selection",
                        "analysis_id": analysis, "domains": len(rows)})
    return figures
