from pathlib import Path
import os

os.environ["MPLBACKEND"] = "Agg"
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

out = Path("results/gate6")


def read(n, g=3):
    return pd.read_csv(f"results/gate{g}/{n}.tsv", sep="\t", low_memory=False)


blue, orange, green, pink = "#0072B2", "#D55E00", "#008866", "#B45189"
cm = LinearSegmentedColormap.from_list("signed", [blue, "#fcfbf8", orange])
cm.set_bad("#adb4bc")
plt.rcParams.update(
    {
        "font.size": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "axes.edgecolor": "#93a5ae",
        "text.color": "#14334a",
        "axes.labelcolor": "#14334a",
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 10,
        "axes.titlesize": 10,
    }
)


def start(r, height=8):
    return plt.subplots(
        len(r), 1, figsize=(7.15, height), height_ratios=r, layout="constrained"
    )


def end(i):
    name = [
        "fig1_cross_species_wound_atlas",
        "fig2_human_infection_deconvolution",
        "fig3_infection_wound_overlap",
        "fig4_residual_collinearity_and_animal_bridge",
        "fig5_biomarker_confounding_audit",
    ][i - 1]
    for ext in ["png"]:
        plt.savefig(f"figures/gate6/{name}.{ext}", dpi=300)
    plt.close()


def heat(ax, x, rows, cols, bound, fmt=""):
    z = np.array(x, float)
    ax.pcolormesh(
        z, cmap=cm, vmin=-bound, vmax=bound, edgecolors="white", linewidth=0.45
    )
    ax.invert_yaxis()
    ax.set_xticks(np.arange(len(cols)) + 0.5, cols)
    ax.set_yticks(np.arange(len(rows)) + 0.5, rows)
    ax.tick_params(length=0, labelsize=7)
    for (i, j), v in np.ndenumerate(z):
        ax.text(
            j + 0.5,
            i + 0.5,
            "–" if np.isnan(v) else format(v, fmt or ".1f"),
            va="center",
            ha="center",
            fontsize=7,
            color="white" if abs(v) > 0.66 * bound else "#142c41",
        )


b = read("biomarker_confounding_audit")
s = b[b.selection_sources.str.contains("SENTINEL")]
f, (a, c, d) = start([0.65, 3, 1.3], 9)
q = read("cell_compartment_proportions", 1).query("compartment=='Epithelium'")
a.axis("off")
a.set_title(
    f"a   Sterile injury   /   {q.library.nunique()} libraries   •   {q.cells.sum():,} epithelial cells"
)
for i, (k, v) in enumerate(q.groupby("dataset")):
    a.text(
        i / 3,
        0.8,
        f"{k}    {v.library.nunique()} libraries\n"
        + [
            "Human ex vivo + animals in vivo",
            "Mouse pools, one per condition",
            "Macaque, separate time groups",
        ][i]
        + f"\n{v.cells.sum():,} cells",
        va="top",
        fontsize=7.5,
        linespacing=1.6,
        bbox=dict(fc="#edf4f7", ec="none", pad=5),
    )
c.set_title("b   Epithelial wound effects   /   log₂ fold change")
heat(
    c,
    s.filter(regex="_sterile_log2FC$"),
    s.human_symbol,
    [
        "Human\nex vivo",
        "Macaque",
        "Mouse",
        "Macaque\nday 1",
        "Macaque\nday 3",
        "Mouse pool\nday 1",
    ],
    5,
)
t = read("tier_threshold_sensitivity", 1)
t = (
    t[t.tier.isin(["Tier_1A", "Tier_1B"])]
    .pivot(index=["state", "threshold"], columns="tier", values="genes")
    .loc[["pan_epithelial", "Basal_Limbal", "Superficial"]]
)
x = np.arange(9)
for k, col in [("Tier_1B", blue), ("Tier_1A", green)]:
    d.bar(
        x,
        t[k],
        bottom=0 if k == "Tier_1B" else t.Tier_1B,
        color=col,
        label=k.replace("_", " "),
    )
for j, v in enumerate(t.sum(axis=1)):
    d.text(j, v + 20, str(v), ha="center", fontsize=7)
d.set_xticks(x, [str(i[1]) for i in t.index])
d.set(
    xlabel="Pan-epithelial                       Basal / limbal                         Superficial\nAbsolute log₂ fold change threshold",
    ylabel="Genes",
    ylim=(0, 1600),
)
d.legend(frameon=False)
d.set_title("c   Mechanically supported genes by epithelial state")
end(1)


def de(n, k):
    r = pd.read_csv(f"results/gate2/gse{n}_de_results.tsv.gz", sep="\t")
    if n == 58291:
        r = r[r.analysis_set.eq("trimmed27")]
    return r[r.contrast.eq(k + "_vs_Control")].set_index("gene_id").log2FC


v = de(241715, "BacterialFungal")
p = pd.concat([de(58291, "Combined_Infection"), v], axis=1).dropna()
f, (a, c, d) = start([2, 1.45, 1.4], 8.4)
x, y = p.values.T
a.scatter(x, y, s=1, c=blue, alpha=0.18, linewidth=0)
a.set_title(
    f"a   Human infection effects   /   {len(p):,} genes     r = {p.corr().iloc[0, 1]:.3f}     ρ = {p.corr('spearman').iloc[0, 1]:.3f}"
)
a.set(
    xlabel="GSE58291 combined infection, log₂ fold change",
    ylabel="MACE bacterial / fungal, log₂ FC",
)
st = read("gse58291_full_vs_trimmed_sensitivity", 2).pearson_log2FC
a.text(
    0.02,
    0.94,
    f"27 vs 30 arrays, infection vs controls\nminimum r = {st.iloc[:3].min():.3f}",
    transform=a.transAxes,
    va="top",
)
m = read("human_deconvolution_group_shifts", 2)
m = m[m.analysis_set.ne("full30")].pivot(
    index=["cohort", "group"], columns="measure", values="difference_vs_control"
)
names = ["Epithelium", "Stroma", "Neutrophil_Myeloid", "Tcell_Lymphoid"]
c.set_title("b   Mean change from cohort controls   /   A weights and B ranks")
heat(
    c,
    m[[k + "_" + n for k in "AB" for n in names]],
    [
        "MACE · B/F",
        "MACE · Control",
        "MACE · HSV",
        "MACE · KC",
        "Array · Bacteria",
        "Array · Control",
        "Array · Fungi",
    ],
    [k + " " + n for k in "AB" for n in ["Epi", "Stroma", "N/M", "T/L"]],
    0.5,
    ".2f",
)
r = read("deconvolution_cross_method_concordance", 2)
r = (
    r[r.analysis_set.ne("full30")]
    .pivot(index="lineage", columns="cohort", values="spearman_rho")
    .loc[names + ["Neutrophil", "Myeloid"]]
)
for i, col in enumerate(r):
    d.scatter(
        r[col],
        np.arange(6) + 0.18 * i,
        color=[orange, blue][i],
        label=col.upper(),
        s=24,
    )
d.axvline(0.7, color="#949faa", ls="--")
d.set_yticks(
    range(6),
    [
        "Epithelium",
        "Stroma",
        "N/M • retained",
        "T/L • retained",
        "Neutrophil",
        "Myeloid",
    ],
)
d.set(xlim=(-0.15, 1.05), xlabel="Spearman ρ")
d.legend(loc="upper left", frameon=False)
d.set_title("c   Agreement between methods   /   dashed line at 0.70")
end(2)
h = read("headline_overlap_and_bounds")
h = h[
    (h.analysis_set == "trimmed27")
    | ((h.analysis_set == "all") & ~h.contrast.str.startswith("Combined"))
]
labels = ["Bacteria", "Combined", "Fungi", "MACE B/F", "HSV", "Keratoconus"]
assert h.contrast.str.split("_").str[0].tolist() == [
    "Bacterial",
    "Combined",
    "Fungal",
    "BacterialFungal",
    "HSV",
    "Keratoconus",
]
f, (a, c, d, e) = start([1.5, 2.5, 1.6, 1.15], 9.9)
z = np.arange(6)
a.barh(z, h.overlap_pct, color=blue, height=0.54)
for i, r in enumerate(h.itertuples()):
    a.text(
        r.overlap_pct + 0.25,
        i,
        f"{r.overlap_pct:.2f}%    {r.sign_concordance_pct:.1f}% aligned    OR {r.fisher_OR:.2f}    q {r.fisher_BH_FDR:.2g}",
        va="center",
        fontsize=7,
    )
a.set_yticks(z, labels)
a.set(xlim=(0, 28), xlabel="Share of differentially expressed genes (%)")
a.set_title("a   Core overlap and alignment   /   OR and q test membership only")
w = (
    read("cross_species_wound_program_tiers", 1)
    .set_index("hsapiens")
    .join(v.rename("infection"))
    .dropna(subset=["infection"])
)
w["sterile"] = (
    w[["macaque_log2FC", "mouse_log2FC"]]
    .apply(pd.to_numeric, errors="coerce")
    .mean(axis=1, skipna=False)
)
for k, col in [("Other", "#b1bec5"), ("Tier_1A", blue), ("Tier_1B", orange)]:
    u = w[
        w.primary_tier.eq(k)
        if k != "Other"
        else ~w.primary_tier.isin(["Tier_1A", "Tier_1B"])
    ]
    c.scatter(
        u.sterile,
        u.infection,
        s=4,
        c=col,
        label=k.replace("_", " "),
        linewidth=0,
        alpha=0.7,
    )
for sym, off in [("S100A8", (-8, -18)), ("KRT16", (-47, 5)), ("MMP9", (6, -5))]:
    u = w[w.human_symbol.eq(sym)]
    if len(u):
        c.annotate(
            sym,
            (u.sterile.iloc[0], u.infection.iloc[0]),
            xytext=off,
            textcoords="offset points",
        )
c.axvline(0, color="k", lw=0.4)
c.axhline(0, color="k", lw=0.4)
c.set(
    xlabel="Mean macaque and mouse in vivo log₂ fold change",
    ylabel="MACE B/F log₂ fold change",
)
c.legend(frameon=False, loc="lower right")
c.set_title("b   Direction of response across shared genes")
d.hlines(
    z, h["Core_1.0_overlap_pct"], h["Core_0.25_overlap_pct"], color="#bdcbd2", zorder=0
)
for k, col in zip(
    ["0.25", "0.5", "1.0", "467_replicated"], [green, blue, orange, pink]
):
    d.scatter(h["Core_" + k + "_overlap_pct"], z, c=col, label=k.split("_")[0])
d.scatter(
    read("headline_overlap_and_bounds").query("analysis_set=='full30'").overlap_pct,
    z[:3],
    c="black",
    marker="x",
    label="30 arrays",
)
d.set_yticks(z, labels)
d.legend(ncol=5, loc="upper center", frameon=False)
d.set(ylim=(-0.5, 6.6), xlabel="Overlap (%)")
d.set_title("c   Threshold, pool exclusion and sample sensitivity")
for i, (tag, row) in enumerate(zip(["gse58291", "gse241715"], [1, 3])):
    x = read(tag + "_bootstrap", 5).same_pct
    lo, hi = x.quantile([0.025, 0.975])
    obs = h.iloc[row].sign_concordance_pct
    e.hlines(1 - i, lo, hi, color=blue, lw=2)
    e.scatter(obs, 1 - i, color=orange, zorder=4)
    e.text(
        hi + 0.25, 1 - i, f"{obs:.2f}%  ({lo:.2f}–{hi:.2f})", va="center", fontsize=7
    )
e.set(
    yticks=[1, 0],
    yticklabels=["Combined", "MACE B/F"],
    ylim=(-0.6, 1.6),
    xlim=(74, 105),
    xticks=[75, 80, 85, 90, 95, 100],
    xlabel="Same direction among overlapping genes (%)",
)
e.set_title("d   Observed alignment and central 95% of sample bootstrap estimates")
end(3)


def six(df):
    return df.set_index(["cohort", "contrast", "analysis_set"]).loc[
        pd.MultiIndex.from_frame(h[["cohort", "contrast", "analysis_set"]])
    ]


f, (a, c, e) = start([1.3, 1.2, 1.05], 9.35)
at = read("residual_model_attenuation_summary")
vf = six(read("model_collinearity_summary").query("model=='Model2'"))
for i, (g, col) in enumerate([("WOUND_OVERLAPPING", blue), ("NON_WOUND", orange)]):
    vals = [
        six(
            at[
                (at.gene_group == g)
                & (at.universe == "ALL_COHORT_EXPRESSED")
                & (at.step == "Model0_to_Model" + k)
            ]
        ).attenuation_median_pct
        for k in "12"
    ]
    pos = z + i * 0.28
    a.hlines(pos, *vals, color=col)
    for j, x in enumerate(vals):
        a.scatter(
            x, pos, facecolor=col if j else "white", edgecolor=col, zorder=3, s=31
        )
a.set_yticks(z + 0.14, [f"{n}   {v:.2f}" for n, v in zip(labels, vf.max_VIF)])
a.set(
    xlabel="Median attenuation relative to Model 0 (%)",
    ylabel="Contrast and maximum VIF",
)
a.set_title("a   Conditional effects   /   0 replicated residual genes")
a.legend(
    handles=[
        Line2D(
            [],
            [],
            marker="o",
            color=co,
            mfc=co if j else "white",
            ls="",
            label=n + " M" + str(j + 1),
        )
        for n, co in [("Core", blue), ("Other", orange)]
        for j in range(2)
    ],
    loc="upper center",
    ncol=4,
    frameon=False,
)
a.set_ylim(-0.5, 6.55)
animal = (
    read("animal_comparative_disentanglement")
    .query("universe_n==4514 and target=='Core613'")
    .iloc[[4, 2, 0, 1, 3, 5]]
)
assert animal.cohort.tolist() == ["gse109806"] + ["gse154507"] * 3 + [
    "gse41147",
    "human_gse58291",
]

c.set_yticks(
    z,
    [
        "Cat · culture",
        "Mouse · 6 h",
        "Mouse · day 1",
        "Mouse · day 3",
        "Mouse · epithelium",
        "Human · combined",
    ],
)
for j, r in enumerate(animal.itertuples()):
    for offset, vv, num, den, col in [
        (0, r.overlap_pct, r.overlap_n, r.responsive_n, blue),
        (53, r.sign_concordance_pct, r.same_direction_n, r.sign_evaluable_n, green),
    ]:
        c.barh(j, vv * 0.22, left=offset, color=col, height=0.53)
        c.text(offset + 23, j, f"{num}/{den}  ({vv:.2f}%)", va="center", fontsize=7.4)
c.set(xlim=(0, 105), ylim=(5.6, -1.1), xticks=[])
for x, label, col in [
    (0, "Core / responsive", blue),
    (53, "Aligned / overlapping", green),
]:
    c.text(x, -0.63, label, fontsize=8, color=col, weight="bold")
c.set_title("b   Shared background of 4,514 genes   /   bars scaled to percentages")
for j, tag in enumerate(["gse58291", "gse241715"]):
    loo = read(tag + "_omit_self", 5).query("symbol=='S100A8'").iloc[0]
    raw = read(tag + "_intervals", 5)
    records = list(raw.loc[raw.gene_id == loo.gene_id].itertuples()) + [loo]
    for k, r in enumerate(records):
        pos = 3 - k + 0.13 - j * 0.26
        col = [blue, orange][j]
        e.plot([r.lower, r.upper], [pos, pos], color=col, lw=1.5)
        e.scatter(
            r.beta,
            pos,
            color=col,
            s=18,
            label=(["Combined", "MACE B/F"][j] if k == 0 else None),
        )
e.axvline(0, color="grey", lw=0.7, ls="--")
e.set(
    yticks=[3, 2, 1, 0],
    yticklabels=["Group only", "+ immune", "+ wound", "Omit S100A8"],
    xlabel="Group coefficient (log₂ fold change)",
    ylim=(-0.55, 4.2),
)
e.legend(loc="upper center", ncol=2, frameon=False)
e.set_title("c   S100A8 coefficients and pointwise 95% intervals")
end(4)

f, (a, c) = start([5.7, 1], 9.55)
cols = [
    "mechanical_macaque_D1_sterile_log2FC",
    "mechanical_macaque_D3_sterile_log2FC",
    "mechanical_mouse_sterile_log2FC",
    "discovery_Model0_log2FC",
    "validation_Model0_log2FC",
    "discovery_Model0_to_Model2_attenuation_pct",
    "validation_Model0_to_Model2_attenuation_pct",
]
for j, k in enumerate(cols):
    for i, x in enumerate(b[k]):
        limit = 100 if j > 4 else 6
        a.add_patch(
            plt.Rectangle(
                (j, i), 1, 1, fc=cm(0.5 + 0.5 * x / limit), ec="white", lw=0.35
            )
        )
        a.text(
            j + 0.5,
            i + 0.5,
            "–" if np.isnan(x) else format(x, ".0f" if j > 4 else ".1f"),
            ha="center",
            va="center",
            fontsize=7,
            color="white" if abs(x) > 0.66 * limit else "#142c41",
        )
a.set(xlim=(0, 7), ylim=(len(b), 0))
a.set_yticks(
    np.arange(len(b)) + 0.5,
    b.human_symbol
    + "    "
    + b.primary_tier.str.replace("Tier_", "").str.replace(
        "OUTSIDE_EXPRESSED_STRICT9373", "out"
    ),
    fontsize=7,
)
a.set_xticks(
    np.arange(7) + 0.5,
    ["Mac D1", "Mac D3", "Mouse D1", "Array", "MACE", "Array %", "MACE %"],
)
a.tick_params(length=0, labelsize=7)
a.axhline(len(s), lw=1, c="black")
a.set_title("a   Mechanical and infection effects   /   attenuation (%)")
ax = read("six_axis_disentanglement").iloc[:6]
c.barh(
    z,
    ax.axis_M0_DEG_wound_overlap_pct,
    color=green,
    height=0.5,
    label="Core / baseline DEGs",
)
c.scatter(
    ax.axis_Model2_retained_pct, z, c=orange, label="Model 2 / all tested", zorder=3
)
c.set_yticks(
    z,
    [
        "Barrier / migration",
        "Acute inflammation",
        "Interferon",
        "Matrix",
        "Cell cycle",
        "Immune infiltration",
    ],
    fontsize=7,
)
c.set(xlim=(-4, 105), xlabel="Percentage within indicated denominator")
c.legend(loc="upper right", frameon=False, fontsize=7)
c.set_title("b   MACE bacterial / fungal disease   /   selected panels")
end(5)
