"""Independent row-based scorer. Uses no scanner, BAM, or triage internals."""
import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path


LOF = ("CONFIRMED_TRUE_LOF", "HETEROZYGOUS_LOF")
ERROR = "ASSEMBLY_POLISHING_ERROR"
ABSTENTIONS = ("PLATFORM_DISCORDANT_UNRESOLVED", "AMBIGUOUS_PARALOG_OR_MAPPING",
               "INSUFFICIENT_EVIDENCE_UNRESOLVED")
LABELS = {*LOF, ERROR, *ABSTENTIONS}


def read_rows(path, label_column, allow_unknown=False):
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"id", label_column}.issubset(reader.fieldnames or []):
            raise ValueError(f"{path} requires id and {label_column}")
        for row in reader:
            label = row[label_column]
            if not row["id"] or row["id"] in rows or None in row:
                raise ValueError(f"missing, duplicate or malformed ID in {path} line {reader.line_num}")
            if label not in LABELS and (label != "" or not allow_unknown):
                raise ValueError(f"unknown label {label!r} in {path} line {reader.line_num}")
            rows[row["id"]] = row
    return rows


def rate(events, total):
    result = {"numerator": events, "denominator": total, "rate": None, "wilson_95_ci": None}
    if total:
        fraction = events / total
        z = 1.959963984540054
        denominator = 1 + z * z / total
        midpoint = (fraction + z * z / (2 * total)) / denominator
        width = z * math.sqrt(fraction * (1 - fraction) / total + z * z / (4 * total * total)) / denominator
        result.update(rate=fraction, wilson_95_ci=[max(0.0, midpoint - width), min(1.0, midpoint + width)])
    return result


def evaluate(truth_file, audit_file):
    truth = read_rows(truth_file, "expected_label", allow_unknown=True)
    predictions = read_rows(audit_file, "label")
    sites, confusion = [], Counter()
    for key in sorted(truth.keys() | predictions.keys()):
        expected = truth.get(key, {}).get("expected_label", "")
        actual = predictions.get(key, {}).get("label", "")
        if not actual:
            status = "MISSING_PREDICTION"
        elif not expected:
            status = "UNKNOWN_TRUTH"
        else:
            status = "AGREE" if expected == actual else "DISAGREE"
        sites.append(dict(id=key, expected_label=expected, predicted_label=actual, status=status,
                          reason_code=predictions.get(key, {}).get("reason_code", "")))
        if expected:
            confusion[(expected, actual or "MISSING_PREDICTION")] += 1
    matrix = [dict(expected_label=expected, predicted_label=predicted, count=count)
              for (expected, predicted), count in sorted(confusion.items())]
    lof_sites = [row for row in sites if row["expected_label"] in LOF]
    error_sites = [row for row in sites if row["expected_label"] == ERROR]
    scored_by_truth = Counter(row["expected_label"] for row in sites if row["predicted_label"])
    abstained_by_truth = Counter(row["expected_label"] for row in sites
                                 if row["predicted_label"] in ABSTENTIONS)
    summary = {
        "false_error_rate": rate(sum(row["predicted_label"] == ERROR for row in lof_sites), len(lof_sites)),
        "false_error_rate_by_truth": {
            label: rate(confusion[label, ERROR], sum(row["expected_label"] == label for row in lof_sites))
            for label in LOF
        },
        "abstention_rate": rate(sum(row["label"] in ABSTENTIONS for row in predictions.values()), len(predictions)),
        "abstention_rate_by_truth": {
            label: rate(abstained_by_truth[label], scored_by_truth[label]) for label in sorted(LABELS)
        },
        "assembly_error_recall": rate(confusion[ERROR, ERROR], len(error_sites)),
        "missing_predictions": sum(row["status"] == "MISSING_PREDICTION" for row in sites),
        "predictions_with_unknown_truth": sum(row["status"] == "UNKNOWN_TRUTH" for row in sites),
        "abstention_reasons": dict(Counter(row.get("reason_code", "") for row in predictions.values()
                                           if row["label"] in ABSTENTIONS)),
    }
    return summary, sites, matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth", required=True, type=Path)
    parser.add_argument("--predictions", required=True, type=Path)
    parser.add_argument("--allow-scan-misses", action="store_true")
    arguments = parser.parse_args()
    summary, sites, matrix = evaluate(arguments.truth, arguments.predictions)
    print(json.dumps({"metrics": summary, "site_scores": sites, "confusion": matrix}, indent=2))
    return 2 if summary["missing_predictions"] and not arguments.allow_scan_misses else 0


if __name__ == "__main__":
    raise SystemExit(main())
