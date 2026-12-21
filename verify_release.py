"""Verify the bundled ECM-12 summary results without access to individual-level inputs."""

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results/major_revision/focused_revision"
EXPECTED_GENES = ["MMP2", "FN1", "MMP9", "ITGB1", "PXDN", "COL1A1",
                  "SPP1", "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1"]


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="	"))


def check(condition, message):
    if not condition:
        raise SystemExit(message)


def main():
    lock = read(ROOT / "results/reanalysis/phase0_definition_lock/signature_definition_final.tsv")
    check([row["gene"] for row in lock] == EXPECTED_GENES, "Unexpected frozen ECM-12 roster.")
    bayes = read(RESULTS / "bulk_bayesprism_associations.tsv")
    primary = {row["cohort"]: int(row["n"]) for row in bayes if row["scope"] == "all_primary"}
    check(primary == {"TCGA": 152, "CGGA_325": 85, "CGGA_693": 133} and len(bayes) == 6,
          "Unexpected BayesPrism cohort counts.")
    comparisons = read(RESULTS / "comparator_effects_common_donors.tsv")
    check(len(comparisons) == 126 and all(row["status"] == "evaluated" for row in comparisons),
          "Incomplete common-donor signature benchmark.")
    external = read(RESULTS / "GSE182109_gene_summary.tsv")
    external = [row for row in external if row["panel"] == "author"]
    check({row["gene"] for row in external} == set(EXPECTED_GENES)
          and all(int(row["n_donors"]) == 8 for row in external),
          "The external gene-level results do not match the fixed panel or donor count.")
    performance = read(RESULTS / "survival_external_performance_with_risk_sets.tsv")
    check(len(performance) == 40 and {row["target"] for row in performance} == {"CGGA_325", "CGGA_693"},
          "Incomplete external survival performance table.")
    print("Release checks passed: ECM-12 roster, three BayesPrism cohorts, 126 signature "
          "comparisons, external gene summaries and survival performance.")


if __name__ == "__main__":
    main()
