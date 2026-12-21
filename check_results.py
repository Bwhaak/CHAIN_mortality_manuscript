"""Check submitted aggregate results. With --outputs, also check a private rerun."""
import argparse
import csv
import math
import re
from collections import Counter
from pathlib import Path

source = Path(__file__).resolve().parent / "source_data"


def check(ok, label):
    if not ok:
        raise ValueError(label)


def load(name, folder=source):
    path = folder / name
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t" if path.suffix == ".tsv" else ","))


def index(records, columns):
    result = {tuple(r[c] for c in columns.split()): r for r in records}
    check(len(result) == len(records), f"Duplicate key in {columns}")
    return result


def near(x, y, eps=1e-8):
    return math.isclose(float(x), float(y), rel_tol=1e-7, abs_tol=eps)


def check_bh(rows, suffix=""):
    ordered = sorted(rows, key=lambda r: float(r["p"+suffix]))
    q = 1.
    for i in range(len(rows), 0, -1):
        row = ordered[i-1]
        q = min(q, float(row["p"+suffix]) * len(rows) / i)
        check(near(q, row["q"+suffix], 1e-13), "Benjamini–Hochberg adjustment")


def significant(row):
    return float(row["q"]) < .05 and float(row["q_r"]) < .05


def check_reference():
    counts = {r["measure"]: int(r["n"]) for r in load("1A_cohort.csv")}
    sites = load("1B_sites.csv")
    check(len(index(sites, "site")) == 9 and len({x["country"] for x in sites}) == 6, "Sites")
    check(sum(int(s["admission_metagenomes"]) for s in sites) ==
          counts["Admission stool metagenomes"] == 1585, "Cohort")
    check(counts["Samples displayed in each TaxUMAP panel"] == 1533, "Projection")
    check(counts["Known species"] + counts["Novel species"] ==
          counts["Species in reference catalogue"] == 3702, "Catalogue")
    weights = load("weights.csv")
    for day, cases, paired in [("30", 162, 149), ("180", 262, 239)]:
        cells = [r for r in weights if r["horizon"] == day]
        check(len(index(cells, "event group_adm")) == 6, "Weight strata")
        for name, n, deaths in [("n_profile", 1573, cases), ("n_paired", 949, paired)]:
            check(sum(int(r[name]) for r in cells) == n and
                  sum(int(r[name]) for r in cells if r["event"] == "1") == deaths, name)
        for r in cells:
            check(near(float(r["weight_stage1"]) * int(r["n_profile"]) / int(r["n_paired"]),
                       r["weight_two_stage"], 6e-7), "Two-stage weights")
    print("1   Nine sites, 1,585 children, 1,533 plotted profiles. Both weight tables agree.")

    auc = load("2AB_prediction.csv")
    check(len(index(auc, "horizon validation model")) == 12, "Prediction models")
    for r in auc:
        check((int(r["n"]), int(r["deaths"])) == {"30":(1565,164), "180":(1546,264)}[r["horizon"]],
              "Prediction denominator")
        check(0 < float(r["lower95"]) <= float(r["auc"]) <= float(r["upper95"]) < 1, "AUC interval")
    plotted = load("2DEF_displayed.csv")
    check(Counter(r["panel"] for r in plotted) == {"D":32, "E":26, "F":7}, "Cox panels")
    for r in load("2DEF_cox_checks.csv"):
        name = r["species"].replace("Campylobacter_D", "Campylobacter")
        shown = any(t["panel"] == r["panel"] and t["species"] == name for t in plotted)
        check(shown == (not r["q"] or float(r["q"]) < .05), "Cox label " + name)
    print("2   Twelve AUC summaries and 32, 26 and 7 species in panels D, E and F.")

    risks = load("3AG_at_risk.csv")
    models = load("3H_models.csv")
    curves = load("3H_curves.csv")
    check(len(models) == 7 and len(curves) == 501, "3H dimensions")
    check(len(index(risks,"species group")) == 14, "Survival groups")
    for m in models:
        sp = m["species"]
        rr = [r for r in risks if r["species"] == sp]
        check(sum(int(r["day_0"]) for r in rr) == 1573, sp)
        check(m["analysis"] == "v19" and int(m["n"]) == 1573 - counts["Lost to follow-up"]
              and int(m["deaths"]) == 262, "3H cohort")
        beta, se = float(m["beta"]), float(m["se"])
        check(near(math.exp(beta), m["OR_per_log10"]) and
              near(math.erfc(abs(beta/se)/math.sqrt(2)), m["p"], 1e-13), sp + " odds ratio or P")
        y0 = float(m["risk_at_min"])
        for i, point in enumerate(curves):
            x = float(point["log10_abundance"])
            check(near(x, -6 + i*(6+float(curves[-1]["log10_abundance"]))/500), "Grid")
            y = 1/(1+(1-y0)/y0*math.exp(-beta*(x+6)))
            check(near(y, point[sp], 1e-11), sp + " curve")
        check(near(curves[-1][sp], m["risk_at_max"]), "Upper endpoint")
    print("3   Seven survival comparisons and 3,507 fitted probabilities for 1,534 children.")

    a, b = load("4A_species.csv"), load("4B_analytes.csv")
    g, mem, pairs = load("4C_groups.csv"), load("4C_members.csv"), load("4D_correlations.csv")
    check(len(index(a, "taxon")) == 105 and len(index(b, "seq_id")) == 6595, "4A–B")
    for family in [a,b,g]:
        check_bh(family)
        if family is not g:
            check_bh(family, "_r")
    check({r["taxon"] for r in a if significant(r)} ==
          {"Ligilactobacillus salivarius", "Limosilactobacillus fermentum"}, "Two joint species")
    both = [r for r in b if significant(r)]
    same = Counter(float(r["z"]) > 0 for r in both if float(r["z"]) * float(r["r"]) > 0)
    check(len(both) == 965 and same == {True:358, False:405}, "Joint plasma associations")
    check(sum(int(r["lysis_reference"]) for r in b) == 2971, "Lysis reference")
    check(Counter(r["group"] for r in mem) == {r["group"]:int(r["n"]) for r in g}, "Group membership")
    check(len(index(mem, "seq_id")) == 69 and set(r["seq_id"] for r in mem) <=
          set(r["seq_id"] for r in b), "Assay IDs")
    check(len(index(pairs, "taxon seq_id")) == 220 and len(set(r["seq_id"] for r in pairs)) == 22
          and set(r["taxon"] for r in pairs) == set(r["taxon"] for r in a if r["in_4D"] == "yes"),
          "Species–protein matrix")
    print("4   Two joint species, 965 joint analytes, 763 concordant associations, 220 correlations.")

    est, km = load("5A_estimates.csv"), load("5B_at_risk.csv")
    check(len(index(est, "species horizon adjustment programme")) == 30, "Figure 5 estimates")
    check(len(index(km, "species state time")) == 168, "Figure 5 risk counts")
    for sp in {x["species"] for x in est}:
        rows = [x for x in km if x["species"] == sp]
        for day, field, expected in [(0,"n_risk",949),(30,"cum_events",149),(180,"cum_events",239)]:
            check(sum(int(r[field]) for r in rows if int(r["time"]) == day) == expected, sp)
        for r in est:
            if r["species"] != sp:
                continue
            for lower, hr, upper in [("mlo","HR_marginal","mhi"), ("wlo","HR_within","whi")]:
                check(0 < float(r[lower]) <= float(r[hr]) <= float(r[upper]), sp + " CI")
            if r["programme"] == "High-risk host response":
                both = [x for x in rows if x["state"] == "both"]
                check(int(r["n_both"]) == sum(int(x["n_risk"]) for x in both if x["time"] == "0")
                      and int(r["ev_both"]) == sum(int(x["cum_events"]) for x in both
                      if x["time"] == r["horizon"]), sp + " state membership")
    print("5   Six species, 30 model rows and 168 survival summaries. Totals agree at days 0, 30 and 180.")


def compare_outputs(work):
    def read(n, name):
        return load(name, work / f"figure_{n}")

    def compare(n, reference, filename, keys, fields, tol=1e-5):
        expected = index(load(reference), keys)
        got = index(read(n, filename), keys)
        check(expected.keys() == got.keys(), filename + " keys")
        for k, row in expected.items():
            for field in fields.split():
                check(near(row[field], got[k][field], tol), f"{filename} {k} {field}")

    check(len(read(1,"fig1_taxumap.tsv")) == len(read(2,"risk.tsv")) == 1533, "TaxUMAP rows")
    scores = index(read(2, "prediction_metrics.csv"), "Horizon Validation Stem")
    for r in load("2AB_prediction.csv"):
        stem = {"Clinical":"Clinical","Microbiome only":"Microbiome","Microbiome + clinical":"Combined"}[r["model"]]
        key = r["horizon"], r["validation"], stem
        for x, y in [("AUC","auc"),("AUC_LCL","lower95"),("AUC_UCL","upper95")]:
            check(near(scores[key][x],r[y],.000501), "AUC " + str(key))
    threshold = (work / "figure_2" / "youden.txt").read_text()
    check(near(threshold, load("2C_risk_scale.csv")[0]["youden_threshold"], .00501), "2C threshold")
    for panel, model in zip("DEF", ("uncorrected", "minimal", "extended")):
        rows = read(2, f"cox_{model}_180d.csv")
        check(len(rows) == 105, "Cox models")
        names = {re.sub("^([A-Za-z]+)_[A-Z]_", r"\1_", r["predictor"].removeprefix("s__"))
                 for r in rows if float(r["P_adjusted"]) < .05}
        labels = {r["species"].replace(" ","_") for r in load("2DEF_displayed.csv") if r["panel"] == panel}
        check(names == labels, "Species in Figure 2" + panel)
    ag = index(read(3,"fig3_numbers_at_risk.tsv"), "species group time")
    for r in load("3AG_at_risk.csv"):
        for day in range(0,181,30):
            row = ag[r["species"],r["group"],str(day)]
            check(int(row["n_risk"]) == int(r[f"day_{day}"]), "3A–G at risk")
    lr = index(read(3, "fig3_logrank.tsv"), "species")
    for r in load("3AG_logrank.csv"):
        for day in [30,180]:
            p = float(lr[r["species"],][f"p_logrank_{day}"])
            check(("p<0.001" if p < .001 else f"p={p:.3f}") == r[f"day_{day}"], "Log-rank P")
    compare(3,"3H_models.csv","3H_models.csv","species","n deaths beta se p risk_at_min risk_at_max",1e-7)
    for r, s in zip(load("3H_curves.csv"), read(3,"3H_curves.csv"), strict=True):
        check(all(near(r[k], s[k], 1e-7) for k in r), "3H prediction grid")
    # Three catalogue taxa have display aliases in S7A. Compare by sorted model tuples.
    fields = "hr lo hi z p q r q_r q_mortality_30".split()
    def tuples(rows):
        return sorted(tuple(float(r[k]) for k in fields) for r in rows)
    for x,y in zip(tuples(load("4A_species.csv")), tuples(read(4,"4A_species.csv")), strict=True):
        check(all(near(u,v,1e-5) for u,v in zip(x,y)), "4A joint statistics")
    compare(4,"4B_analytes.csv","4B_analytes.csv","seq_id","hr lo hi z p q r q_r")
    compare(4,"4C_groups.csv","4C_groups.csv","group","n hr lo hi r p q")
    compare(4,"4D_correlations.csv","4D_correlations.csv","taxon seq_id","r",.000006)
    compare(5,"5A_estimates.csv","species_panel.tsv","species horizon adjustment programme",
            "n_carrier n_both ev_both HR_marginal mlo mhi p_marginal HR_within wlo whi p_within")
    compare(5,"5B_at_risk.csv","km_numbers_at_risk.tsv","species state time","n_risk cum_events surv")
    print("Private outputs agree with the selected aggregate checks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, help="Private CHAIN_OUTPUTS directory after all R scripts have run")
    args = parser.parse_args()
    check_reference()
    if args.outputs is not None:
        compare_outputs(args.outputs)
