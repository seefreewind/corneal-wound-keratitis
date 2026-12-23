from pathlib import Path
import pandas as pd

out = Path("results/gate5")


def save(df, name):
    df.to_csv(out / (name + ".tsv"), sep="\t", index=False, na_rep="NA")


def md(df, doc):
    return (
        "\n".join(
            "| " + " | ".join(map(str, row)) + " |"
            for row in [df.columns, ["---"] * len(df.columns), *df.values.tolist()]
        )
        + "\n\n"
        + doc
        + "\n"
    )


def interval(r):
    return f"{r.beta:.2f} [{r.lower:.2f}, {r.upper:.2f}]"


panel = pd.read_table("results/gate4c/Table2.tsv", dtype=str, keep_default_na=False)
bio = pd.read_table("results/gate3/biomarker_confounding_audit.tsv").set_index(
    "human_symbol"
)
cat = pd.read_table("results/gate2/gse109806_cat_annotation_audit.tsv")
tiers = pd.read_table("results/gate1/cross_species_wound_program_tiers.tsv").set_index(
    "hsapiens"
)


def why(sym):
    record = bio.loc[sym]
    if pd.notna(record.gse109806_FHV1_DMSO_vs_Mock_DMSO_log2FC):
        return "measured"
    ids = cat[cat.human_id == record.gene_id]
    if len(ids) and not ids.expression_filter_pass.any():
        return "filtered"
    if str(record.gene_id).startswith("UNRESOLVED"):
        return "unresolved ID"
    if not len(ids):
        return "no linked ID"
    return "unresolved"


panel["Cat status"] = panel.Marker.map(why)
panel["Tier reason"] = panel.Marker.map(
    lambda x: tiers.tier_reason.get(bio.loc[x, "gene_id"], "OUTSIDE_REFERENCE")
)
summ = []
effect = []
for tag, label in [("gse58291", "Array"), ("gse241715", "MACE")]:
    b = pd.read_table(out / f"{tag}_bootstrap.tsv")
    omitted = pd.read_table(out / f"{tag}_omit_self.tsv").set_index("gene_id")
    m = pd.read_table(out / f"{tag}_intervals.tsv").set_index(["gene_id", "model"])
    for key, x in [
        ("overlap_pct", b.overlap_pct),
        ("same_pct", b.same_pct),
        ("absolute_beta_change", omitted.delta.abs()),
    ]:
        summ.append(
            [
                label,
                key,
                x.count(),
                x.isna().sum(),
                *x.quantile([0.025, 0.5, 0.975]),
                x.max(),
            ]
        )
    for marker in panel.Marker:
        g = bio.loc[marker, "gene_id"]
        if (g, 0) not in m.index:
            continue
        effect.append(
            [
                marker,
                label,
                *[interval(m.loc[g, i]) for i in range(3)],
                interval(omitted.loc[g]) if g in omitted.index else "n/a",
            ]
        )
summary = pd.DataFrame(
    summ,
    columns=[
        "assay",
        "metric",
        "valid",
        "missing",
        "p025",
        "median",
        "p975",
        "maximum",
    ],
)
print(summary.to_string(index=False))
save(summary, "stability")
ci = pd.DataFrame(
    effect, columns=["Marker", "Assay", "Group only", "Immune", "Joint", "Omit self"]
)
save(ci, "Table2B")
save(panel, "Table2")
notes = Path("results/gate4c/Table2.md").read_text().strip().splitlines()[-1]
notes += """ The core comprises 1B (additional human agreement) and 1A (remaining in vivo core). Outside it, 2B indicates human and macaque support without matching mouse support, 2A other qualifying human responses, 3 single-species support and 4 remaining patterns. The TSV gives the specific tier rule. Cat status distinguishes failed expression filtering, unresolved human IDs and IDs without a linked feline record. Missing effects cannot establish biological absence."""
part = md(
    ci,
    "Pointwise 95% moderated intervals for group log₂ coefficients. Array denotes combined discovery, MACE the bacterial/fungal comparison. Rows require a fitted gene. Omit self refits the joint model after removing the focal core gene from wound weights. n/a indicates no core membership. Intervals are descriptive after marker selection.",
)
(out / "Table2.md").write_text(
    "# Table 2A. Marker evidence\n\n"
    + md(panel.drop(columns="Tier reason"), notes)
    + "\n## Table 2B. Conditional effects and precision\n\n"
    + part
)
