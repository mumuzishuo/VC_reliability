#!/usr/bin/env python3
"""Prepare a hash-linked X-Atlas protocol bundle before external responses."""

import argparse
import csv
from importlib import import_module
import json
import math
from pathlib import Path
import shutil

import h5py
import numpy as np

candidate = import_module("02_prepare_xatlas_external")
require = candidate.require
CANDIDATE = Path("results/v01_xatlas_prediction_candidate/job_3239864")
ALIGNED = Path("results/v01_xatlas_shared_gene_axis/job_3249654")
COUNTS = Path("qc/v03_xatlas_count_layout/job_3251048")
COHORTS = {
    "HCT116": Path("qc/v01_xatlas_cell_metadata/job_3249703"),
    "HEK293T": Path("qc/v01_xatlas_cell_metadata/job_3249748"),
}
SPECIFICATION = Path("configs/v01_xatlas_external_protocol.json")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_table(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def readiness(specification):
    count_report = read_json(COUNTS / "summary.json")
    require(count_report["status"] == "COUNT_SAMPLES_CONFIRMED",
            "Both count samples must pass before preparing the protocol")
    feature_sha = candidate.baseline.digest(ALIGNED / "feature_axis.tsv")
    require(feature_sha == specification["feature_axis_sha256"]
            == count_report["feature_axis_sha256"], "The shared feature axis differs")
    reports = {report["cell_line"]: report for report in count_report["cohorts"]}
    require(set(reports) == set(COHORTS), "Count summaries must cover both contexts")
    inputs = {
        **candidate.verify(COUNTS / "SHA256SUMS",
                           COUNTS / "summary.json", COUNTS / "sampled_row_checks.tsv"),
        **candidate.verify(ALIGNED / "SHA256SUMS", ALIGNED / "feature_axis.tsv",
                           ALIGNED / "excluded_features.tsv", ALIGNED / "predictions.h5"),
        **candidate.verify(CANDIDATE / "SHA256SUMS", CANDIDATE / "task_eligibility.tsv"),
    }
    cohort_reports = {}
    for cell_line, directory in COHORTS.items():
        report = read_json(directory / "summary.json")
        inputs.update(candidate.verify(directory / "SHA256SUMS",
                      directory / "summary.json", directory / "task_support.tsv",
                      directory / "gem_control_counts.tsv"))
        require(report["status"] == "CELL_METADATA_CONFIRMED" and report["cell_cohort_confirmed"]
                and report["cell_line"] == cell_line, f"{cell_line} cell cohort is unconfirmed")
        count = reports[cell_line]
        require(count["cell_metadata_summary_sha256"] == inputs[str(directory / "summary.json")],
                f"{cell_line} count and cell audits have different inputs")
        require(count["figshare_file_id"] == report["h5ad_file_id"]
                and count_report["figshare_doi"] == report["figshare_doi"],
                f"{cell_line} source versions differ")
        n_checked = specification["sampled_count_rows_per_context"]
        require(count["status"] == "COUNT_SAMPLE_CONFIRMED" and all(
            count[key] == n_checked for key in (
                "n_rows_checked", "n_rows_with_finite_nonnegative_counts",
                "n_rows_with_integer_counts", "n_rows_with_unique_column_entries",
                "n_rows_matching_total_umis"
            )
        ), f"{cell_line} count or denominator checks failed")
        matrix = count["matrix_candidates"][specification["count_path"]]
        require(matrix["layout"] == specification["count_layout"]
                and matrix["shape"][0] == report["verified_cells"],
                f"{cell_line} count dimensions or layout differ")
        cohort_reports[cell_line] = report
    return inputs, cohort_reports


def frozen_axes(specification):
    features = candidate.read_table(ALIGNED / "feature_axis.tsv")
    tasks = [row for row in candidate.read_table(CANDIDATE / "task_eligibility.tsv")
             if row["include_in_candidate"] == "1"]
    n_tasks, n_genes = specification["n_tasks"], specification["n_expression_genes"]
    require(len(tasks) == n_tasks and len(features) == n_genes, "Frozen panel dimensions differ")
    for cell_line, directory in COHORTS.items():
        support = {row["target_gene_id"]: row for row in candidate.read_table(directory / "task_support.tsv")}
        for task in tasks:
            n = int(support[task["target_gene_id"]]["verified_cells_in_gems_ge30_controls"])
            require(n == int(task[f"{cell_line}_cells_ge30_controls"])
                    and n >= specification["min_perturbation_cells"],
                    f"{cell_line} task support changed for {task['target_gene_id']}")

    scores = specification["risk_scores"]
    with h5py.File(ALIGNED / "predictions.h5", "r") as handle:
        require(handle.attrs["status"] == candidate.STATUS, "Unexpected prediction bundle")
        require(handle.attrs["sources"] == ",".join(specification["sources"]),
                "Unexpected prediction sources")
        for key in ("alpha_paired", "alpha_common"):
            require(handle.attrs[key] == specification[key], f"Calibration differs for {key}")
        require(candidate.baseline.strings(handle["gene_id"]).tolist()
                == [row["gene_id"] for row in features], "Prediction feature order differs")
        for name in ("target_gene_id", "source_perturbation"):
            require(candidate.baseline.strings(handle[name]).tolist()
                    == [row[name] for row in tasks], f"Prediction task order differs for {name}")
        require(handle["paired_raw"].shape == (n_tasks, n_genes)
                and handle["common_raw"].shape == (n_genes,), "Prediction shapes differ")
        for name in ("paired_raw", "common_raw", *scores):
            require(np.isfinite(handle[name][:]).all(), f"Invalid predictions or scores in {name}")
        risk = {name: handle[name][:] for name in scores}
        ties, keep = handle["tie_key"][:], handle["keep_primary_80"][:]

    require(all(values.shape == (n_tasks,) for values in (*risk.values(), ties, keep)),
            "Risk, tie-key or retention axes differ")
    require(len(set(ties)) == n_tasks and np.isin(keep, (0, 1)).all(), "Invalid tie keys or flags")
    order = candidate.baseline.risk_order(risk[specification["primary_risk"]], ties)
    k = math.ceil(specification["nominal_coverage"] * n_tasks)
    expected = np.zeros(n_tasks, dtype=np.uint8)
    expected[order[:k]] = 1
    require(k == specification["n_retained_primary_80"] and np.array_equal(keep, expected),
            "The archived 80-percent policy differs from its declared risk rule")
    ranks = np.empty(n_tasks, dtype=int)
    ranks[order] = np.arange(1, n_tasks + 1)
    policy = [
        dict(target_gene_id=task["target_gene_id"], source_perturbation=task["source_perturbation"],
             **{name: float(risk[name][i]) for name in scores},
             tie_key=int(ties[i]), primary_risk_rank=int(ranks[i]), keep_primary_80=int(keep[i]))
        for i, task in enumerate(tasks)
    ]
    return tasks, policy


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path)
    out = parser.parse_args().output_dir
    require(not out.exists(), f"Use a new output directory: {out}")
    specification = read_json(SPECIFICATION)
    inputs, cohort_reports = readiness(specification)
    tasks, policy = frozen_axes(specification)
    inputs[str(SPECIFICATION)] = candidate.baseline.digest(SPECIFICATION)
    protocol = dict(specification, input_sha256=inputs,
                    predictions_path=str(ALIGNED / "predictions.h5"),
                    cell_cohort_summaries=cohort_reports)
    out.mkdir(parents=True, exist_ok=False)
    candidate.write_json(out / "protocol.json", protocol)
    write_table(out / "task_axis.tsv", tasks)
    write_table(out / "risk_policy.tsv", policy)
    shutil.copyfile(ALIGNED / "feature_axis.tsv", out / "feature_axis.tsv")
    shutil.copyfile(ALIGNED / "excluded_features.tsv", out / "excluded_features.tsv")
    result = dict(
        status="EXTERNAL_PROTOCOL_BUNDLE_PREPARED", protocol_id=specification["protocol_id"],
        n_tasks=len(tasks), n_genes=specification["n_expression_genes"],
        n_retained_primary_80=specification["n_retained_primary_80"],
        cell_contexts_confirmed=list(COHORTS), count_samples_confirmed=True,
        full_matrix_validated=False, full_h5ad_md5_verified=False,
        protocol_tag_pending=True,
        predictions_sha256=inputs[str(ALIGNED / "predictions.h5")],
    )
    candidate.write_json(out / "summary.json", result)
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    main()
