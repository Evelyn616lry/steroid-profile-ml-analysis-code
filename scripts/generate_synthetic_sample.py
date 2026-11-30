"""Generate independent artificial cohorts with the public study column names."""
import csv
import json
import math
from pathlib import Path
import random

ROOT = Path(__file__).resolve().parents[1]
PREDICTORS = ["AGE", "Gender", "BMI", "SBP", "DBP", "ALDO", "A18OHB", "A18OH11DOX",
              "Corticosterone", "Deoxycorticosterone", "A17OHP", "Deoxycortisol", "Cortisol",
              "Cortisone", "A18OHF", "A18OXOF", "DHEAS", "Androstenedione", "T", "P", "E2",
              "LH", "FSH", "PRL", "AngII", "Renin", "ACTH", "NMN", "MN"]
SELECTED = ["A18OHB", "A18OH11DOX", "Cortisone", "A18OHF", "A18OXOF", "Androstenedione", "T"]
FIELDS = ["SampleID", "Cohort", "Result"] + PREDICTORS + ["KCNJ5", "AVS"]
MEDIANS = dict(ALDO=220, A18OHB=1200, A18OH11DOX=55, Corticosterone=8,
               Deoxycorticosterone=0.10, A17OHP=0.7, Deoxycortisol=0.9,
               Cortisol=10, Cortisone=20, A18OHF=2200, A18OXOF=220,
               DHEAS=180, Androstenedione=1.2, T=0.5, P=0.4, E2=30,
               LH=5, FSH=6, PRL=12, AngII=30, Renin=3, ACTH=25, NMN=0.15, MN=25)

def generate():
    rng = random.Random(20261130)
    rows = []
    for cohort, size in [("Training", 196), ("Validation", 84), ("Prospective", 58)]:
        for index in range(size):
            adrenal, androgen = rng.gauss(0, 1), rng.gauss(0, 1)
            male = int(rng.random() < 0.55)
            row = dict(SampleID=f"SYN_{cohort[:3].upper()}_{index+1:03d}", Cohort=cohort,
                       AGE=round(min(78, max(22, rng.gauss(51, 11)))), Gender=male,
                       BMI=round(min(39, max(17, rng.gauss(25.5, 3.2))), 3),
                       SBP=round(rng.gauss(150, 15)), DBP=round(rng.gauss(91, 9)))
            for name, median in MEDIANS.items():
                loading = 0.40 * adrenal if name in SELECTED or name == "ALDO" else 0.0
                if name in ["T", "Androstenedione", "DHEAS"]:
                    loading = 0.38 * androgen + (1.2 * male if name == "T" else 0)
                row[name] = round(median * math.exp(loading + rng.gauss(0, 0.40)), 7)
            score = 0.7 * adrenal - 0.25 * androgen - 0.18 * male + rng.gauss(0, 1.25)
            row["Result"] = int(rng.random() < 1 / (1 + math.exp(-score)))
            row["KCNJ5"] = int(rng.random() < 0.67)
            row["AVS"] = round(2 + math.exp(rng.gauss(2.5, 0.75)), 6)
            rows.append(row)
    development = [r for r in rows if r["Cohort"] != "Prospective"]
    grouped = rng.sample(range(196), 15) + rng.sample(range(196, 280), 4)
    for index in grouped:
        for name in SELECTED + ["Cortisol", "Corticosterone"]:
            development[index][name] = ""
    remaining = [i for i in range(196) if i not in grouped]
    development[rng.choice(remaining)]["T"] = ""
    destination = ROOT / "data"
    destination.mkdir(exist_ok=True)
    cohorts = {
        "synthetic_sample_data.csv": rows,
        "synthetic_development.csv": development,
        "synthetic_prospective.csv": [r for r in rows if r["Cohort"] == "Prospective"],
    }
    for filename, data in cohorts.items():
        with (destination / filename).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(data)
    report = dict(seed=20261130, generator="Independent artificial log-normal latent-factor simulation",
                  real_participant_input_files=[], rows=len(rows), development_rows=280,
                  training_demo_rows=196, validation_demo_rows=84, prospective_rows=58,
                  candidate_predictors=29, selected_predictors=SELECTED,
                  missing_candidate_cells=sum(row[name] == "" for row in rows for name in PREDICTORS),
                  prospective_missing_candidate_cells=sum(row[name] == "" for row in cohorts["synthetic_prospective.csv"] for name in PREDICTORS))
    assert report["missing_candidate_cells"] == 172
    assert report["prospective_missing_candidate_cells"] == 0
    (destination / "synthetic_validation_report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report))

if __name__ == "__main__":
    generate()
