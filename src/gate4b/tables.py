from pathlib import Path
import csv

out = Path("results/gate4c")


def read(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def write(name, rows):
    with open(out / (name + ".tsv"), "w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerows(rows)
    with open(out / (name + ".md"), "w") as f:
        for i, row in enumerate(rows):
            print(
                "| " + " | ".join(str(v).replace("|", "/") for v in row) + " |", file=f
            )
            if not i:
                print("| " + " | ".join(["---"] * len(row)) + " |", file=f)


roles = {
    "146276": (
        "Human, macaque and mouse epithelial scRNA-seq",
        "Laser and limbal injury. Donor pairing unresolved. Human ex vivo only.",
        "GEO",
    ),
    "247392": (
        "Mouse corneal scRNA-seq",
        "Mechanical support only. Pools lack biological replication.",
        "19, 20",
    ),
    "276184": (
        "Macaque epithelial scRNA-seq",
        "Mechanical time groups. No longitudinal inference.",
        "22",
    ),
    "278797": (
        "Macaque long-read single-cell data",
        "Dependent companion. No independent replication credit.",
        "23",
    ),
    "58291": (
        "Human corneal microarray",
        "Primary discovery. All arrays retained in sensitivity analysis. Cadaver controls.",
        "7",
    ),
    "241715": (
        "Human corneal MACE",
        "Independent clinical comparison. HSV activity mixed. KC structural comparator.",
        "8",
    ),
    "154507": (
        "Mouse corneal bulk RNA-seq",
        "Non-diabetic time series only. Descriptive library agreement. Untreated baseline.",
        "28",
    ),
    "41147": (
        "Mouse epithelial microarray",
        "Pool-level analysis. Naive controls. Pretreatment arm excluded.",
        "15",
    ),
    "345831": (
        "Disputed reference identity",
        "Excluded because of incompatible reference metadata.",
        "GEO",
    ),
    "109806": (
        "Feline epithelial culture RNA-seq",
        "Exploratory vehicle comparison. Separate FPKM normalization runs.",
        "26",
    ),
    "186433": (
        "Human corneal scRNA-seq",
        "Donor-balanced reference only. Pooled limbus counted once.",
        "18",
    ),
}
t = [["GEO", "Material and assay", "Unit and scope", "Use and limitation", "Reference"]]
for r in read("results/gate0_5/locked_cohort_roster.tsv"):
    k = r["gse"]
    m, u, ref = roles[k[3:]]
    t.append(
        [
            k,
            m,
            r["verified_n_and_limits"].replace(
                "UNREPORTED_IN_PUBLICATION", "unreported"
            ),
            u,
            ref,
        ]
    )
write("Table1", t)
b = read("results/gate3/biomarker_confounding_audit.tsv")
t = [
    [
        "Marker",
        "Tier",
        "Human ex vivo",
        "Mac",
        "Mouse",
        "Mac D1",
        "Mac D3",
        "Mouse D1",
        "Array",
        "MACE",
        "Array Δ%",
        "MACE Δ%",
        "Mouse 6h/1d/3d",
        "Mouse epi",
        "Cat",
    ]
]
for r in b:

    def sign(i):
        x = list(r.values())[i - 1]
        return ("↑" if float(x) > 0 else "↓" if float(x) < 0 else "=") if x else "NA"

    t.append(
        [
            r["human_symbol"],
            r["primary_tier"]
            .replace("OUTSIDE_EXPRESSED_STRICT9373", "out")
            .replace("Tier_", ""),
        ]
        + [
            format(float(list(r.values())[j - 1]), ".2f")
            if list(r.values())[j - 1]
            else "NA"
            for j in [6, 8, 10, 12, 14, 16, 19, 24, 23, 28]
        ]
        + ["/".join(sign(j) for j in [33, 29, 31]), sign(35), sign(37)]
    )
write("Table2", t)
with open(out / "Table2.md", "a") as f:
    print(
        "\nAll rows meet HIGH_WOUND_CONFOUNDING, an operational flag. First 23 rows are sentinels. Effects are log₂ fold changes. Mac denotes macaque. Array and MACE show baseline combined discovery and bacterial/fungal validation. Δ% denotes Model 0 to Model 2 attenuation, with negative values indicating amplification. Arrows indicate effect direction only. NA denotes missing information. Out denotes absence from the expressed three-species background. [Unrounded source](../gate3/biomarker_confounding_audit.tsv).",
        file=f,
    )
