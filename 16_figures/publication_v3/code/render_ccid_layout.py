"""Render the frozen v3 panel inputs as two-column CCID submission figures.

Run "plot" with the figure runtime and "compose" with a Python environment
containing pypdf and Pillow. Compose also uses Poppler's pdftoppm.
"""
import argparse
import os
import json
import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import subprocess
import textwrap

FIGURE_WIDTH_MM = 180
OUTER_MM = 2.5
ROW_GAP_MM = 2.0
COL_GAP_MM = 3.0
PDF_DPI = 450
DELIVERY_DPI = 1200
MAIN = tuple(f"Figure{i}" for i in range(1, 8))
SUPPLEMENT = tuple(f"FigureS{i}" for i in range(1, 13))

# Each row lists letter/width weights, in reading order, and its height in mm.
LAYOUTS = {
    "Figure1": [("A:1", 26), ("B:1 C:1.17", 49), ("D:1 E:1", 45), ("F:1.06 G:1", 53)],
    "Figure2": [("A:0.94 B:1.16", 43), ("C:0.94 D:1.16", 43), ("E:0.82 F:1.28", 46), ("G:1", 42), ("H:0.88 I:1.22", 38), ("J:1 K:1", 64)],
    "Figure3": [("A:1 B:1", 45), ("C:1 D:1", 49), ("E:0.72 F:1.08 G:1.20", 58)],
    "Figure4": [("A:1 B:1", 49), ("C:1.33 D:0.77", 56), ("E:0.90 F:1.2", 48), ("G:1", 45)],
    "Figure5": [("A:0.76 B:1.12 C:1.12", 60), ("D:0.96 E:1.14", 53), ("F:1 G:1.1", 59)],
    "Figure6": [("A:1.02 B:1.08", 50), ("C:1.1 D:1", 53), ("E:0.85 F:1.25", 49), ("G:1", 53)],
    "Figure7": [("A:0.92 B:1.18", 48), ("C:0.92 D:1.18", 51), ("E:0.92 F:1.18", 59), ("G:1", 28)],
    "FigureS1": [("A:1 B:1", 43), ("C:1 D:1", 49), ("E:0.85 F:1.15", 45)],
    "FigureS2": [("A:1 B:1", 43), ("C:1 D:1", 43), ("E:0.92 F:1.08", 44)],
    "FigureS3": [("A:1 B:1", 47), ("C:1 D:1", 48), ("E:1 F:1", 49)],
    "FigureS4": [("A:1 B:1", 48), ("C:1 D:1", 48), ("E:1 F:1", 48)],
    "FigureS5": [("A:1.12 B:0.88", 50), ("C:1 D:1", 45), ("E:0.90 F:1.10", 45)],
    "FigureS6": [("A:0.91 B:1.09", 46), ("C:1.12 D:0.88", 52), ("E:1 F:1.08", 55)],
    "FigureS7": [("A:1 B:1", 44), ("C:1 D:1", 44), ("E:0.91 F:1.09", 49)],
    "FigureS8": [("A:1.07 B:0.93", 51), ("C:1 D:1", 56), ("E:1 F:1", 53)],
    "FigureS9": [("A:1 B:1", 69), ("C:1 D:1", 61), ("E:1.15 F:0.85", 61)],
    "FigureS10": [("A:1 B:1", 66), ("C:0.9 D:1.10", 63), ("E:1.12 F:0.88", 69)],
    "FigureS11": [("A:1 B:1", 49), ("C:1.14 D:0.86", 55), ("E:1 F:1", 51)],
    "FigureS12": [("A:1 B:1", 47), ("C:1 D:1", 45), ("E:1 F:1", 52)],
}

TITLES = {
    "workflow": "Study design", "cohorts": "Cohorts used in the main analyses",
    "psych_corr": "Insomnia sample correlations", "hair_corr": "FFA sample correlations",
    "hair_volcano": "FFA differential expression", "psych_volcano": "Insomnia differential expression",
    "hair_topheat": "Top ten FFA genes", "psych_topheat": "Top ten insomnia genes",
    "overlap": "Directional gene overlap", "concordance": "Cross-cohort effect sizes",
    "sharedheat": "Shared expression across cohorts", "rho": "Effect-size correlation",
    "stability": "Candidate retention", "GOUp": "GO terms · Shared up", "GODown": "GO terms · Shared down",
    "ReactomeUp": "Reactome · Shared up", "ReactomeDown": "Reactome · Shared down",
    "KEGGUp": "KEGG · Shared up", "KEGGDown": "KEGG · Shared down",
    "hallmark": "Concordant Hallmark pathways", "nes": "All Hallmark pathways",
    "pathnet": "Leading-edge genes", "tf": "Transcription factor activity",
    "ppi": "STRING functional network", "centrality": "Centrality percentiles",
    "replication": "Directional replication in a separate FFA cohort",
    "gf_model": "Pretrained Geneformer workflow", "gf_pca": "Geneformer cell embeddings",
    "gf_priority": "Candidate embedding shifts", "evidence": "Evidence across the original candidates",
    "sc_qc": "Cells retained per donor", "umap": "Scalp cell lineages", "umap_condition": "Donor groups on the same map",
    "composition": "Recovered cell fractions", "dot": "Candidate expression by lineage",
    "pb_effect": "Donor pseudobulk effects", "pb_fdr": "Pseudobulk FDR by lineage",
    "ko_model": "Virtual perturbation workflow", "coverage_count": "Testable targets by lineage",
    "kooe": "Predicted KO and OE responses", "dose": "IRF1 responses by expression multiplier",
    "downstream": "IRF1 downstream genes in T/NK", "pathways": "IRF1 pathway responses in T/NK",
    "KO_null": "KO versus matched controls", "OE_null": "OE versus matched controls",
    "drug_model": "Compound ranking workflow", "drug_ranks": "Top compound rank uncertainty",
    "drug_scatter": "Hair and shared signature ranks", "drug_control": "Input direction and zero controls",
    "drug_comparator": "Comparison with LINCS connectivity", "drug_alignment": "Compound and KO signature similarity",
    "mechanism": "Observed evidence, model predictions and open hypotheses",
    "KO_all": "KO responses across targets", "OE_all": "OE responses across targets",
    "KO_consistency": "Donor agreement after KO", "OE_consistency": "Donor agreement after OE",
    "KO_path": "IRF1 KO pathway responses", "OE_path": "IRF1 OE pathway responses",
    "ko_coverage": "Target and lineage coverage", "core_retention": "Evidence for the four candidates",
    "sample_medians": "Insomnia normalization sensitivity", "selection": "Selection sequence",
}

INK = "#20323D"
TEAL = "#006780"
BLUE = "#0072B2"
ORANGE = "#D55E00"
PALE = "#EAF2F5"
MUTED = "#5F7180"
MISSING = "#E6EBEF"
POINT_PER_MM = 72 / 25.4

# The flow layouts rephrase the already documented stages for the available space.
WORKFLOW = (
    "Public cohort\nselection", "Separate FFA and\ninsomnia models", "Signed shared\nexpression",
    "Pathways, network\nand Geneformer", "Separate FFA cohort\nand scalp atlas",
    "Virtual perturbation\nand compound ranks",
)
EVIDENCE_STEPS = (
    "Shared expression\n+ immune enrichment", "Directional FFA\nreplication",
    "Scalp expression\nlocalization", "Context-dependent\nKO/OE responses",
    "Effects on cell state", "Compound reversal\nof gene programs",
)

def source_specs(root, name):
    specs = json.loads((root / name / "spec.json").read_text())
    if name == "Figure2":
        source = root.parents[1] / "15_statistics/redribbon_normalization/rank_overlap_grid.csv.gz"
        specs.extend([
            dict(letter="J", key="redribbon_original", kind="redribbon", source=str(source),
                 title="Rank overlap with deposited processing", version="Deposited processing"),
            dict(letter="K", key="redribbon_quantile", kind="redribbon", source=str(source),
                 title="Rank overlap after quantile normalization", version="Additional quantile normalization"),
        ])
    return specs

def rows_for(root, name):
    specs = source_specs(root, name)
    layout = LAYOUTS[name]
    by_letter = {s["letter"]: s for s in specs}
    y = OUTER_MM
    slots = []
    for row, height in layout:
        parts = [(part.split(":")[0], float(part.split(":")[1])) for part in row.split()]
        width = FIGURE_WIDTH_MM - 2 * OUTER_MM - COL_GAP_MM * (len(parts) - 1)
        weight_total = sum(weight for _, weight in parts)
        x = OUTER_MM
        for letter, weight in parts:
            w = width * weight / weight_total
            slots.append(dict(x=x, y=y, w=w, h=height, spec=by_letter[letter]))
            x += w + COL_GAP_MM
        y += height + ROW_GAP_MM
    assert [slot["spec"]["letter"] for slot in slots] == [s["letter"] for s in specs], name
    return slots, y - ROW_GAP_MM + OUTER_MM

def style_settings(plt):
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 7.1, "axes.labelsize": 7.7,
        "xtick.labelsize": 6.9, "ytick.labelsize": 6.9, "legend.fontsize": 6.7,
        "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
        "axes.linewidth": 0.6, "xtick.major.width": 0.55, "ytick.major.width": 0.55,
        "xtick.major.size": 2.8, "ytick.major.size": 2.8, "legend.borderaxespad": .45,
        "pdf.fonttype": 42, "savefig.facecolor": "white",
        "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold", "mathtext.cal": "Arial"
    })

def draw_flow(ax, data, spec):
    from matplotlib.patches import FancyBboxPatch
    ax.set_axis_off()
    key = spec["key"]
    if key in {"workflow", "mechanism"}:
        labels = WORKFLOW if key == "workflow" else EVIDENCE_STEPS
        for i, label in enumerate(labels):
            x = (i + .5) / len(labels)
            observed = i < 3
            background = PALE if key == "workflow" or observed else "#F6F7F8"
            ax.add_patch(FancyBboxPatch((x - .072, .24), .144, .54, transform=ax.transAxes,
                        boxstyle="round,pad=0.003,rounding_size=0.025", ec="none", fc=background))
            if key == "mechanism":
                prefix = "Observed" if observed else "Predicted" if i == 3 else "Hypothesis"
                ax.text(x, .65, prefix, ha="center", va="center", transform=ax.transAxes,
                        color=TEAL if observed else MUTED, fontsize=7.2, fontweight="bold")
            ax.text(x, .48 if key == "workflow" else .41, label, ha="center", va="center",
                    transform=ax.transAxes, fontsize=7.25, linespacing=1.2)
            if i < len(labels) - 1:
                ax.annotate("", xy=(x + .091, .51), xytext=(x + .074, .51),
                            xycoords="axes fraction", arrowprops={
                                "arrowstyle": "->", "color": MUTED, "lw": .75,
                                "linestyle": "--" if key == "mechanism" and i >= 3 else "-"
                            })
        return
    rename = {
        "Independent hair + scalp scRNA support": "Separate FFA replication and scalp localization",
        "LINCS comparison; not independent validation": "Descriptive LINCS comparison",
        "Compare with same-TF matched donor null": "Compare with matched transcription factor controls",
    }
    labels = [rename.get(label, label) for label in data["label"]]
    ys = [1 - (i + .55) / len(labels) for i in range(len(labels))]
    ax.plot([.052, .052], [ys[-1], ys[0]], transform=ax.transAxes, color="#B7CBD4", lw=1.0)
    for y, label in zip(ys, labels):
        ax.scatter(.052, y, color=TEAL, s=12, transform=ax.transAxes, zorder=3)
        ax.text(.11, y, "\n".join(textwrap.wrap(label, 36, break_long_words=False)),
                transform=ax.transAxes, va="center", fontsize=7.7, linespacing=1.09)

def draw_heat(ax, data, spec):
    import numpy as np
    import pandas as pd
    from matplotlib.colors import LinearSegmentedColormap, ListedColormap
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator
    key = spec["key"]
    matrix = data.set_index("label").apply(pd.to_numeric, errors="coerce")
    if len(matrix) > 32:
        matrix = matrix.T
    values = matrix.to_numpy()
    binary = spec.get("binary", False)
    seq = spec.get("sequential", False)
    if key in {"pb_effect", "psych_corr", "hair_corr"}:
        seq = False
    limits = spec.get("limits")
    if binary:
        limits = [0, 1]
        cmap = ListedColormap([MISSING, BLUE])
    elif seq:
        limits = limits or [0, max(np.nanmax(values), 1e-9)]
        cmap = LinearSegmentedColormap.from_list("seq", ["#FAFBFC", "#77ADC4", "#005075"])
    else:
        span = max(np.nanmax(abs(values)), 1e-9)
        limits = limits or [-span, span]
        cmap = LinearSegmentedColormap.from_list("signed", [ORANGE, "#FFFDF9", BLUE])
    cmap.set_bad("#D6DDE1")
    im = ax.imshow(values, cmap=cmap, vmin=limits[0], vmax=limits[1],
                   aspect="auto", interpolation="nearest")
    ax.spines[["top", "right", "bottom", "left"]].set_visible(False)
    ax.tick_params(length=0, pad=3)
    rows = [str(v).replace("_", " ") for v in matrix.index]
    if spec.get("hide_ticks"):
        ax.set_yticks([])
    else:
        y_wrap = 27 if key in {"pathways","KO_path","OE_path"} else 24
        ax.set_yticks(range(len(rows)), [textwrap.fill(v, y_wrap, break_long_words=False) for v in rows])
    if key in {"hair_topheat", "psych_topheat", "sharedheat"}:
        ncol = len(matrix.columns)
        groups = (
            [(0,12,"Controls"), (12,ncol,"FFA cases")] if key == "hair_topheat" else
            [(0,25,"Controls"), (25,ncol,"Insomnia cases")] if key == "psych_topheat" else
            [(0,12,"FFA controls"), (12,48,"FFA cases"), (48,73,"Insomnia controls"), (73,ncol,"Insomnia cases")]
        )
        ax.set_xticks([(start + stop-1)/2 for start,stop,_ in groups], [t for _,_,t in groups])
        for start, _, _ in groups[1:]:
            ax.axvline(start - .5, color="white", lw=1.2)
        if key == "sharedheat":
            ax.axvline(47.5, color=INK, lw=1)
    elif spec.get("hide_x") or spec.get("hide_ticks"):
        ax.set_xticks([])
    else:
        cols = [str(v).replace("_", " ") for v in matrix.columns]
        if key in {"evidence", "core_retention"}:
            cols = [textwrap.fill(v.replace("Hair replica", "FFA replication"), 15) for v in cols]
        elif key in {"drug_control", "drug_alignment", "sensitivity"}:
            cols = [textwrap.fill(v, 14, break_long_words=False) for v in cols]
        elif len(cols) > 3 and max(map(len, cols), default=0) > 5:
            cols = [textwrap.fill(v, 13, break_long_words=False) for v in cols]
        rotate = 29 if key in {"drug_alignment","KO_all","OE_all","KO_consistency","OE_consistency","ko_coverage","KO_path","OE_path","sensitivity","pb_effect","pb_fdr","pair_core","gf_oe"} else 0
        ax.set_xticks(range(len(cols)), cols, rotation=rotate, ha="right" if rotate else "center")
    if spec.get("annotate"):
        for i,j in np.ndindex(values.shape):
            value = values[i,j]
            if np.isfinite(value):
                color = "white" if value > (limits[0]+limits[1])/2 else INK
                ax.text(j,i,f"{value:g}", ha="center", va="center", color=color, fontsize=7)
    if binary:
        ax.legend(handles=[Patch(facecolor=BLUE, label="Criterion met"),
                   Patch(facecolor=MISSING, label="Criterion unmet")],
                  ncols=2, loc="lower center", bbox_to_anchor=(.5,1.035), frameon=False,
                  handlelength=1.0, columnspacing=1.3)
        return
    units = {
        "pb_effect": r"$\mathrm{log}_{2}$FC", "pb_fdr": "FDR", "ko_coverage": "Donors", "eligibility": "Donors",
        "gf_balance": "Cells", "downstream": "Δ log expr.", "pathways": "Δ log expr.",
        "KO_path": "Δ log expr.", "OE_path": "Δ log expr.", "KO_all": "Rescue (%)",
        "OE_all": "Rescue (%)", "sensitivity": "Rescue (%)", "drug_alignment": "Cosine",
        "drug_control": r"$\mathrm{log}_{10}$ rank", "centrality": "Percentile",
        "KO_consistency": "Fraction", "OE_consistency": "Fraction", "hair_corr": "ρ", "psych_corr": "ρ",
    }
    bar = ax.figure.colorbar(im, ax=ax, fraction=.047, pad=.035, shrink=.78)
    # These ticks stay consistent across panels with the same explicitly specified scale.
    bar.ax.yaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
    bar.ax.tick_params(axis="y", width=.5, length=2, labelsize=6.75)
    bar.outline.set_linewidth(.55)
    unit = units.get(key, "Gene z" if "heat" in key else "")
    if unit:
        bar.set_label(unit, rotation=270, labelpad=9, fontsize=6.6)

def draw_dot(ax, data):
    import numpy as np
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.ticker import MaxNLocator
    rows = list(data.row.unique())
    cols = list(data.col.unique())
    xs = data.col.map({v:i for i,v in enumerate(cols)})
    ys = data.row.map({v:i for i,v in enumerate(rows)})
    ok = data.value.notna()
    cmap = LinearSegmentedColormap.from_list("expression", [ORANGE, "#FFFDF9", BLUE])
    marks = ax.scatter(xs[ok], ys[ok], s=3+55*data.size_value[ok], c=data.value[ok],
                       cmap=cmap, vmin=-2, vmax=2, edgecolors=INK, linewidths=.35)
    ax.scatter(xs[~ok], ys[~ok], marker="x", s=12, c=MUTED, lw=.65)
    ax.set_xticks(range(len(cols)), cols, rotation=27, ha="right")
    ax.set_yticks(range(len(rows)), [r.replace("_"," ") for r in rows])
    ax.set_ylim(len(rows)-.45,-.55)
    ax.set_xlim(-.55,len(cols)-.45)
    ax.tick_params(length=0)
    ax.grid(axis="y", color="#E8EDEF", lw=.5)
    ax.set_axisbelow(True)
    ax.spines[["top","right","left","bottom"]].set_visible(False)
    bar = ax.figure.colorbar(marks, ax=ax, fraction=.045, pad=.035, shrink=.72)
    bar.set_label("Gene z", rotation=270, labelpad=9, fontsize=6.6)
    bar.ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
    keys = [ax.scatter([], [], s=3+55*size, facecolor="#D8E5EC", edgecolors=INK,
                       linewidth=.35, label=f"{size:.0%}") for size in [.25,.5,.75]]
    keys.append(ax.scatter([],[],s=11,marker="x",c=MUTED,lw=.65,label="Missing"))
    ax.legend(handles=keys, title="Cells expressing gene", title_fontsize=6.7, ncols=4,
              loc="lower center", bbox_to_anchor=(.5,1.035), frameon=False,
              columnspacing=.7, handletextpad=.2)

def draw_cohorts(ax, data):
    from matplotlib.patches import Rectangle
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    headers = [(0.025, "Cohort"), (.51, "Cases"), (.67, "Controls"), (.84, "Tissue · assay")]
    for i,(x,label) in enumerate(headers):
        ax.text(x,.92,label,ha="left" if i==0 else "center",va="center",fontsize=7.1,
                color=MUTED, fontweight="bold")
    for i,row in enumerate(data.itertuples()):
        y = .76 - i*.195
        if i%2==0:
            ax.add_patch(Rectangle((0,y-.09),1,.18,fc="#F1F5F7",ec="none"))
        ax.text(.025,y,row.label.replace("\n"," · "),va="center",fontsize=7.2)
        for x,n,color in [(.51,row.Disease,ORANGE),(.67,row.Control,"#BAC9D1")]:
            ax.scatter(x,y,c=color,s=19+2.9*n,edgecolors="none",zorder=2)
            ax.text(x,y,str(n),ha="center",va="center",fontsize=7,
                    color="white" if x==.51 and n>15 else INK,zorder=3)
        ax.text(.84,y,f"{row.tissue}\n{row.type}",ha="center",va="center",fontsize=7.0,linespacing=1.18)

def draw_connections(ax, data):
    from numpy import linspace
    ax.set_axis_off()
    sources = list(dict.fromkeys(data.source))
    targets = list(dict.fromkeys(data.target))
    left = dict(zip(sources,linspace(.82,.17,len(sources))))
    right = dict(zip(targets,linspace(.87,.12,len(targets))))
    ax.set(xlim=(0,1),ylim=(0,1))
    for row in data.itertuples():
        ax.plot([.40,.72],[left[row.source],right[row.target]],color="#9DB4BF",lw=.65,zorder=1)
    for word,y in left.items():
        ax.scatter(.40,y,color=TEAL,s=12,zorder=2)
        ax.text(.35,y,textwrap.fill(word,13,break_long_words=False),ha="right",va="center",fontsize=6.65)
    for word,y in right.items():
        ax.scatter(.72,y,color=ORANGE,s=11,zorder=2)
        ax.text(.76,y,word,ha="left",va="center",fontsize=6.85)

def keep_common_legend(ax, key):
    previous = ax.get_legend()
    if previous is None:
        return
    handles = previous.legend_handles
    names = [item.get_text() for item in previous.get_texts()]
    if not names:
        return
    previous.remove()
    cols = min(3, len(names))
    anchor = (.5, 1.045)
    anchor_style = "lower center"
    if key == "dose":
        anchor = (.5, 1.01)
    if key == "composition":
        cols, anchor = 3, (.5,1.05)
    if key == "umap_condition":
        return
    ax.legend(handles,names,ncols=cols,loc=anchor_style,bbox_to_anchor=anchor,frameon=False,
              handlelength=1.2,columnspacing=.75,handletextpad=.35,labelspacing=.3,
              borderaxespad=.08,fontsize=6.65)

def prettify_axis(ax, spec, source):
    import numpy as np
    from matplotlib.ticker import FuncFormatter, MaxNLocator
    key, kind = spec["key"], spec["kind"]
    if kind == "box":
        if key == "libraries":
            ax.yaxis.set_major_formatter(FuncFormatter(lambda value,_: f"{value:g}"))
            ax.set_ylabel("Library size (million reads)")
        else:
            for label in ax.get_xticklabels():
                label.set_rotation(37)
    if key in {"hair_volcano","psych_volcano","ptsd_volcano","mdd_volcano","bipolar_volcano"}:
        ax.set_xlabel(r"$\mathrm{log}_{2}$ fold change")
        ax.set_ylabel(r"$-\mathrm{log}_{10}$ FDR")
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
        if key in {"hair_volcano","psych_volcano"}:
            ax.set_xlim(source["volcano_range"][0])
            ax.set_ylim(source["volcano_range"][1])
    if key in {"hair_pca","psych_pca","gf_pca"}:
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    if key in {"umap","umap_condition"}:
        ax.set_xlim(source["umap_range"][0])
        ax.set_ylim(source["umap_range"][1])
        ax.set_xlabel("UMAP 1")
        ax.set_ylabel("UMAP 2")
        for item in ax.texts:
            item.set_fontsize(6.6)
    if key == "composition":
        for label in ax.get_xticklabels():
            label.set_rotation(35)
    if key in {"concordance","covariate","normalization","replication"}:
        ax.set_xlabel(ax.get_xlabel().replace("log2FC",r"$\mathrm{log}_{2}$ fold change"))
        ax.set_ylabel(ax.get_ylabel().replace("log2FC",r"$\mathrm{log}_{2}$ fold change"))
    if key in {"coverage_count","overlap","stability"}:
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6,integer=True))
        ax.margins(x=.18)
    if key == "drug_comparator":
        for label in list(ax.texts):
            label.remove()
    if key == "rho":
        ax.set_xticks(np.linspace(-1,1,5))
        ax.set_xlabel("Spearman ρ")
    if key in {"replication","concordance","kooe"}:
        relocate_gene_labels(ax,key)
    if key == "hallmark":
        expansions = {"Interferon Gamma Response":"Interferon gamma response",
                      "Inflammatory Response":"Inflammatory response",
                      "TNF-alpha Signaling via NF-kB":"TNFα signaling via NF-κB",
                      "IL-2/STAT5 Signaling":"IL-2/STAT5 signaling"}
        ticks = ax.get_yticklabels()
        ax.set_yticks(ax.get_yticks(), [expansions.get(label.get_text().replace("\n"," "),
                     label.get_text().replace("\n"," ")) for label in ticks])
    if ax.get_legend():
        keep_common_legend(ax,key)

def relocate_gene_labels(ax,key):
    from matplotlib.text import Annotation
    annotations = [label for label in ax.texts if isinstance(label,Annotation)]
    coords = [(label.get_text(), label.xy) for label in annotations]
    for label in annotations:
        label.remove()
    if key=="kooe":
        targets = {"IRF1 / T/NK":(.54,.86), "STAT1 / Melanocyte":(.63,.28)}
    else:
        coords.sort(key=lambda info:(info[1][1],info[1][0]),reverse=True)
        levels = [.88,.77,.66,.55]
        targets = {name:(.76,levels[i]) for i,(name,_) in enumerate(coords)}
    for name,xy in coords:
        if name in targets:
            ax.annotate(name,xy,xytext=targets[name],textcoords="axes fraction",fontsize=6.75,
                        arrowprops=dict(arrowstyle="-",lw=.55,color=MUTED,shrinkA=3,shrinkB=2),
                        va="center",ha="left")


def draw_redribbon(ax, data, spec):
    import numpy as np
    from matplotlib.colors import LinearSegmentedColormap, PowerNorm
    from matplotlib.ticker import FuncFormatter, MultipleLocator

    scores = data[data.preprocessing == spec["version"]]
    grid = scores.pivot(index="insomnia_rank", columns="ffa_rank", values="score")
    x, y = grid.columns.to_numpy(), grid.index.to_numpy()
    half_step = (x[1] - x[0]) / 2
    extent = (x[0] - half_step, x[-1] + half_step, y[0] - half_step, y[-1] + half_step)
    cmap = LinearSegmentedColormap.from_list(
        "redribbon", ["#F4F7FA", "#B9DAE1", "#56A8B6", "#246081", "#152746"]
    )
    maximum = np.ceil(data.score.max() / 5) * 5
    image = ax.imshow(grid.to_numpy(), origin="lower", extent=extent, interpolation="nearest",
                      cmap=cmap, norm=PowerNorm(.5, vmin=0, vmax=maximum))
    ax.axhline(0, color="#667585", ls="--", lw=.45)
    ax.axvline(0, color="#667585", ls="--", lw=.45)
    concordant = scores[np.sign(scores.ffa_rank) == np.sign(scores.insomnia_rank)]
    peak_indices = concordant.groupby(concordant.ffa_rank > 0).score.idxmax()
    peaks = concordant.loc[peak_indices]
    ax.scatter(peaks.ffa_rank, peaks.insomnia_rank, s=22, facecolors="none", edgecolors="white", linewidths=1.1)
    ax.scatter(peaks.ffa_rank, peaks.insomnia_rank, s=22, facecolors="none", edgecolors=INK, linewidths=.48)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(MultipleLocator(4000))
        axis.set_major_formatter(FuncFormatter(lambda x, _: f"{x / 1000:+g}k" if x else "0"))
    ax.set_xlabel("FFA signed rank depth")
    ax.set_ylabel("Insomnia signed rank depth")
    colorbar = ax.figure.colorbar(image, ax=ax, fraction=.055, pad=.035, shrink=.79,
                                 ticks=np.arange(0, maximum + 1, 5))
    colorbar.set_label(r"$-\log_{10}$ raw $P$", fontsize=6.7)
    colorbar.ax.tick_params(labelsize=6.7)


def draw_enrichment(ax, data, x_max):
    import numpy as np
    from matplotlib.ticker import MaxNLocator
    yy = np.arange(len(data))
    substitutions = {"Immunoregulatory Interactions Between a Lymphoid and a non-Lymphoid Cell":
                     "Lymphoid–non-lymphoid immune interactions"}
    labels = []
    for text in data.label:
        label = re.sub(r" \(GO:\d+\)$", "", text)
        label = substitutions.get(label,label)
        label = label.replace("Positive Regulation","Positive reg.").replace("Negative Regulation","Negative reg.")
        labels.append(textwrap.fill(label,32,break_long_words=False))
    ax.hlines(yy,0,data.value,color="#A8BBC5",lw=.7)
    ax.scatter(data.value,yy,s=12+3*np.sqrt(data.size_value),
               c=np.where(data.padj<.05,BLUE,"#9EADB7"),edgecolors="none",zorder=3)
    ax.axvline(-np.log10(.05),ls=":",c=INK,lw=.65)
    ax.set(xlim=(0,x_max),ylim=(len(data)-.45,-.55))
    ax.set_yticks(yy, labels)
    ax.tick_params(axis="y", length=0)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.set_xlabel(r"$-\mathrm{log}_{10}$ BH FDR")
    ax.spines["left"].set_visible(False)


def bounds(frames, axis):
    import numpy as np
    values = np.concatenate([frame[axis].dropna().to_numpy() for frame in frames])
    lo, hi = values.min(), values.max()
    pad = .065 * (hi-lo)
    return [float(lo-pad),float(hi+pad)]

def scale_inputs(root, pd):
    volcano_inputs = [pd.read_csv(root / s["source"]) for s in source_specs(root,"Figure2")
                      if s["key"] in {"hair_volcano","psych_volcano"}]
    extent = max(abs(f.x.to_numpy()).max() for f in volcano_inputs)
    limits = [-float(extent*1.06),float(extent*1.06)]
    umap_inputs = [pd.read_csv(root / s["source"]) for s in source_specs(root,"Figure5") if s.get("umap")]
    assert len(umap_inputs) == 2
    assert umap_inputs[0][["x","y"]].equals(umap_inputs[1][["x","y"]])
    enrich_ranges = {}
    specs = {s["key"]: s for s in source_specs(root,"FigureS4")}
    for library in ("GO","KEGG","Reactome"):
        peaks = [pd.read_csv(root / specs[library+direction]["source"]).value.max() for direction in ("Up","Down")]
        enrich_ranges.update({library+direction: max(max(peaks)*1.09,1.42) for direction in ("Up","Down")})
    return {"volcano_range": [limits,[0,bounds(volcano_inputs,"y")[1]]],
            "umap_range": [bounds(umap_inputs,"x"),bounds(umap_inputs,"y")],
            "enrichment_range":enrich_ranges}

def draw_panel(slot, root, output, scale, engine, pd, plt):
    spec = slot["spec"]
    key = spec["key"]
    w, h = slot["w"], slot["h"]
    header = TITLES.get(key,spec["title"])
    header = textwrap.fill(header, width=max(17,round(w*.56)),break_long_words=False)
    lines = header.count("\n")+1
    head_mm = 6.1 if lines==1 else 9.6
    notes = {
        "kooe": "No matched comparison passed FDR < 0.05",
        "KO_null": "Across 174 comparisons, minimum FDR = 0.819",
        "OE_null": "Across 174 comparisons, minimum FDR = 0.819",
        "drug_comparator": r"$n$ = 1,311 · Spearman ρ = 0.112 · $P$ ≈ $4.7\times 10^{-5}$",
    }
    if key in notes or key in {"umap","umap_condition"}:
        head_mm += 3.7
    fig, ax = plt.subplots(figsize=(w/25.4,h/25.4),layout="constrained")
    fig.get_layout_engine().set(w_pad=.058,h_pad=.049,rect=(.005,.006,.985,1-head_mm/h))
    fig.text(.008,1-1.0/h,spec["letter"],ha="left",va="top",
             fontsize=10.3,fontweight="bold",color=INK)
    fig.text(.008+5.4/w,1-1.55/h,header,ha="left",va="top",fontsize=8.15,fontweight="bold",
             color=INK,linespacing=1.12)
    if key in notes:
        fig.text(.008+5.4/w,1-(head_mm-4.0)/h,notes[key],ha="left",va="top",fontsize=6.9,color=MUTED)
    if key == "umap_condition":
        from matplotlib.lines import Line2D
        handles = [Line2D([],[],marker="o",markersize=3.5,linestyle="None",
                   markeredgewidth=0,color=c,label=l)
                   for c,l in [("#A6B4BE","Control"),(ORANGE,"Disease")]]
        fig.legend(handles=handles,loc="center",bbox_to_anchor=(.53,1-7.3/h),ncols=2,
                   handlelength=1.0,handletextpad=.3,columnspacing=.8,frameon=False)

    if spec["kind"] in {"flow","heat","cohort","dot","enrich","redribbon"} or key=="pathnet":
        data = pd.read_csv(root / spec["source"])
        functions = {"flow":draw_flow,"heat":draw_heat,"cohort":draw_cohorts,"dot":draw_dot}
        if key == "pathnet":
            draw_connections(ax,data)
        elif spec["kind"] == "enrich":
            draw_enrichment(ax,data,scale["enrichment_range"][key])
        elif spec["kind"] == "redribbon":
            draw_redribbon(ax,data,spec)
        elif spec["kind"] in {"flow","heat"}:
            functions[spec["kind"]](ax,data,spec)
        else:
            functions[spec["kind"]](ax,data)
    else:
        engine.draw(ax,spec,width=w/25.4)
        ax.set_title("",loc="left")
        prettify_axis(ax,spec,scale)

    left, bottom, right = .005, .006, .01
    for _ in range(3):
        fig.get_layout_engine().set(rect=(left,bottom,1-left-right,1-head_mm/h-bottom))
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        bbox = fig.get_tightbbox(renderer)
        if bbox.x0 >= -.016 and bbox.y0 >= -.016 and bbox.x1 <= w/25.4+.015 and bbox.y1 <= h/25.4+.015:
            break
        if bbox.x0 < 0:
            left += (-bbox.x0*25.4 + 1)/w
        if bbox.x1 > w/25.4:
            right += ((bbox.x1*25.4-w) + 1)/w
        if bbox.y0 < 0:
            bottom += (-bbox.y0*25.4 + 1)/h
    else:
        raise ValueError((output.name,key,"panel text exceeds box",bbox.extents,w/25.4,h/25.4))
    if (ax.get_window_extent(renderer).width/fig.dpi*25.4 < 9 or
            ax.get_window_extent(renderer).height/fig.dpi*25.4 < 8):
        raise ValueError((output.name,key,"plot area too narrow or short"))
    fig.savefig(output,dpi=PDF_DPI,format="pdf",metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)

def render(root,build,names):
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import figure_engine as engine
    import matplotlib.pyplot as plt
    import pandas as pd
    engine.O = root.resolve()
    style_settings(plt)
    scale = scale_inputs(root,pd)
    for name in names:
        directory = build/"panels"/name
        directory.mkdir(parents=True,exist_ok=True)
        slots,h = rows_for(root,name)
        for slot in slots:
            draw_panel(slot,root,directory/(slot["spec"]["letter"]+".pdf"),scale,engine,pd,plt)
        layout = {"height_mm":h,"panels":slots}
        (directory/"layout.json").write_text(json.dumps(layout))
        print(f"Rendered {name} ({len(slots)} panels, {h:g} mm tall)",flush=True)

def compose_pdf(build,name):
    from pypdf import PdfReader, PdfWriter, Transformation
    source = build/"panels"/name
    layout = json.loads((source/"layout.json").read_text())
    height = layout["height_mm"]
    writer = PdfWriter()
    dest = writer.add_blank_page(width=FIGURE_WIDTH_MM*POINT_PER_MM,height=height*POINT_PER_MM)
    for s in layout["panels"]:
        reader = PdfReader(source/(s["spec"]["letter"]+".pdf"))
        x = s["x"] * POINT_PER_MM
        y = (height-s["y"]-s["h"])*POINT_PER_MM
        dest.merge_transformed_page(reader.pages[0],Transformation().translate(x,y),expand=False)
    pdf = build/"pdf"/(name+".pdf")
    pdf.parent.mkdir(parents=True,exist_ok=True)
    writer.write(pdf)
    return pdf

def export_one(build,name,final):
    from PIL import Image
    pdf = compose_pdf(build,name)
    out = build/"previews"
    out.mkdir(parents=True,exist_ok=True)
    if not final:
        subprocess.run(["pdftoppm","-r","160","-singlefile","-png",str(pdf),str(out/name)],check=True)
        return name
    raw = out/(name+"-submission")
    subprocess.run(["pdftoppm","-r",str(DELIVERY_DPI),"-singlefile",str(pdf),str(raw)],check=True)
    source = raw.with_suffix(".ppm")
    Image.MAX_IMAGE_PIXELS = 180_000_000
    with Image.open(source) as draft:
        folder = build/"delivery"/("supplementary/figures" if name.startswith("FigureS") else "figures")
        folder.mkdir(parents=True,exist_ok=True)
        filename = name.replace("FigureS","Figure S") if name.startswith("FigureS") else name.replace("Figure","Figure ")
        target = folder/(filename+".tiff")
        draft.convert("RGB").save(target,dpi=(DELIVERY_DPI,DELIVERY_DPI),compression="tiff_lzw")
        assert target.stat().st_size < 50_000_000, (target,target.stat().st_size)
        with Image.open(target) as check:
            assert check.mode=="RGB" and check.n_frames==1 and check.info["dpi"]==(1200.0,1200.0)
    source.unlink()
    return name

def write_gallery(build,names):
    from PIL import Image, ImageDraw
    from pypdf import PdfWriter
    writer = PdfWriter()
    for name in names:
        writer.append(build/"pdf"/(name+".pdf"))
    writer.write(build/"CCID_Main_Figures_Preview.pdf")

    group = [name for name in ("Figure2","Figure4","Figure5") if name in names]
    if not group:
        return
    cells = [Image.open(build/"previews"/(name+".png")).convert("RGB") for name in group]
    w = 490
    for diagram in cells:
        diagram.thumbnail((w-18,610))
    overview = Image.new("RGB",(w*len(cells),max(diagram.height for diagram in cells)+42),"#EDF0F2")
    draw = ImageDraw.Draw(overview)
    for i,(name,diagram) in enumerate(zip(group,cells)):
        x = i*w+(w-diagram.width)//2
        overview.paste(diagram,(x,29))
        draw.text((i*w+12,8),name.replace("Figure","Figure "),fill=INK)
    overview.save(build/"CCID_Figures_2_4_5_Preview.png")

def export(build,names,final):
    with ProcessPoolExecutor(max_workers=2) as pool:
        jobs = {name:pool.submit(export_one,build,name,final) for name in names}
        for task in jobs.values():
            print("Exported",task.result(),flush=True)
    if not final:
        selected = [name for name in MAIN if name in names]
        if selected:
            write_gallery(build,selected)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase",choices=("plot","preview","submission"))
    parser.add_argument("--root",type=Path,default=Path(os.environ.get("FFA_INSOMNIA_WORKSPACE", Path(__file__).resolve().parents[3])) / "16_figures/publication_v3",
                        help="Publication v3 folder containing specs, CSV panel inputs and figure_engine.py")
    parser.add_argument("--build",type=Path,required=True,help="Writable staging folder for rendered figures")
    parser.add_argument("figures",nargs="*",choices=MAIN+SUPPLEMENT)
    args = parser.parse_intermixed_args()
    names = args.figures or MAIN+SUPPLEMENT
    if args.phase == "plot":
        render(args.root,args.build,names)
    else:
        export(args.build,names,args.phase=="submission")

if __name__ == "__main__":
    main()
