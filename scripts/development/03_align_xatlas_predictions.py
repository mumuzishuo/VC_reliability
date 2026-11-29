#!/usr/bin/env python3
"""Align the archived X-Atlas predictions to columns verified in both H5ADs."""

import argparse
import csv
from importlib import import_module
import json
from pathlib import Path

import h5py
import numpy as np

candidate = import_module("02_prepare_xatlas_external")
require = candidate.require


def read_crosswalk(directory, cell_line, axis, axis_sha256):
    summary = json.loads((directory / "summary.json").read_text(encoding="utf-8"))
    require(summary["cell_line"] == cell_line, f"Unexpected cell line in {directory}")
    require(summary["feature_axis_sha256"] == axis_sha256,
            f"{cell_line} was audited against a different candidate feature table")

    rows = candidate.read_table(directory / "feature_h5ad_mapping.tsv")
    keys = [(row["gene_id"], int(row["gene_token_id"])) for row in rows]
    require(keys == axis, f"{cell_line} gene IDs or tokens differ from the candidate axis")
    columns = [int(row["h5ad_column_0based"]) for row in rows if row["status"] == "mapped"]
    require(len(rows) == summary["n_candidate_genes"] and len(columns) == summary["n_mapped"],
            f"{cell_line} mapping row counts disagree with its summary")
    require(len(columns) == len(set(columns))
            and all(0 <= col < summary["n_var_rows"] for col in columns),
            f"{cell_line} has repeated or out-of-range H5AD columns")
    return rows, summary


def shared_features(axis, hct_rows, hek_rows):
    shared, excluded, candidate_columns = [], [], []
    for index, ((gene, token), hct, hek) in enumerate(zip(axis, hct_rows, hek_rows)):
        require(hct["release_gene_name"] == hek["release_gene_name"],
                f"Release gene names differ for {gene}")
        if hct["status"] == hek["status"] == "mapped":
            shared.append((gene, token, int(hct["h5ad_column_0based"]),
                           int(hek["h5ad_column_0based"])))
            candidate_columns.append(index)
        else:
            excluded.append((gene, hct["release_gene_name"], hct["status"], hek["status"]))
    require(bool(shared), "No expression genes have verified columns in both contexts")
    return shared, excluded, candidate_columns


def project_predictions(directory, summary, axis, shared, candidate_columns):
    genes = [gene for gene, _ in axis]
    tasks = [row for row in candidate.read_table(directory / "task_eligibility.tsv")
             if row["include_in_candidate"] == "1"]
    n_tasks, n_genes = len(tasks), len(genes)
    require((n_tasks, n_genes) == (summary["n_tasks"], summary["n_genes"]),
            "Candidate table dimensions disagree with the Step 30 summary")
    task_datasets = (*candidate.RISK_SCORES, "tie_key", "keep_primary_80")
    with h5py.File(directory / "predictions.h5", "r") as handle:
        attributes = dict(handle.attrs)
        require(attributes["status"] == summary["status"] == candidate.STATUS
                and attributes["sources"] == candidate.SOURCES, "Unexpected prediction source")
        for field in ("alpha_paired", "alpha_common"):
            require(attributes[field] == summary[field], f"Step 30 {field} mismatch")
        require(candidate.baseline.strings(handle["gene_id"]).tolist() == genes,
                "Step 30 H5 gene order differs from the candidate table")
        require(handle["paired_raw"].shape == (n_tasks, n_genes)
                and handle["common_raw"].shape == (n_genes,),
                "Unexpected Step 30 prediction dimensions")
        require(all(handle[name].shape == (n_tasks,) for name in task_datasets),
                "Unexpected Step 30 risk or retention dimensions")
        arrays = {name: handle[name][:] for name in task_datasets}
        for name in ("target_gene_id", "source_perturbation"):
            labels = candidate.baseline.strings(handle[name])
            require(labels.tolist() == [row[name] for row in tasks],
                    f"Step 30 H5 task order differs for {name}")
            arrays[name] = labels
        arrays["paired_raw"] = handle["paired_raw"][:][:, candidate_columns]
        arrays["common_raw"] = handle["common_raw"][:][candidate_columns]

    keep = arrays["keep_primary_80"]
    require(np.isin(keep, (0, 1)).all() and np.count_nonzero(keep)
            == summary["n_retained_primary_80"], "Step 30 retained-task count mismatch")
    arrays["gene_id"] = [row[0] for row in shared]
    attributes.update(atlas_axis_confirmed=True, cell_cohort_confirmed=False)
    return arrays, attributes


def write_tsv(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate-dir", required=True, type=Path)
    parser.add_argument("--hct116", required=True, type=Path)
    parser.add_argument("--hek293t", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    out = args.output_dir
    require(not out.exists(), f"Use a new output directory: {out}")

    feature_path = args.candidate_dir / "feature_axis.tsv"
    axis = [(row["gene_id"], int(row["external_gene_token_id"]))
            for row in candidate.read_table(feature_path)]
    require(len({gene for gene, _ in axis}) == len(axis)
            and len({token for _, token in axis}) == len(axis),
            "Candidate gene IDs and tokens must be unique")
    axis_sha256 = candidate.baseline.digest(feature_path)
    hct, hct_summary = read_crosswalk(args.hct116, "HCT116", axis, axis_sha256)
    hek, hek_summary = read_crosswalk(args.hek293t, "HEK293T", axis, axis_sha256)
    for key in ("figshare_doi", "gene_metadata_sha256"):
        require(hct_summary[key] == hek_summary[key], f"Audit summaries disagree on {key}")
    shared, excluded, columns = shared_features(axis, hct, hek)

    old_summary = json.loads((args.candidate_dir / "summary.json").read_text(encoding="utf-8"))
    arrays, attributes = project_predictions(args.candidate_dir, old_summary, axis, shared, columns)
    summary = dict(old_summary, n_genes=len(shared), n_candidate_genes=len(axis),
                   n_excluded_genes=len(excluded),
                   n_shared_genes_with_different_columns=sum(a != b for _, _, a, b in shared),
                   atlas_axis_confirmed=True, cell_cohort_confirmed=False,
                   figshare_doi=hct_summary["figshare_doi"],
                   figshare_file_ids={"HCT116": hct_summary["file_id"],
                                      "HEK293T": hek_summary["file_id"]})

    out.mkdir(parents=True, exist_ok=False)
    write_tsv(out / "feature_axis.tsv", ("gene_id", "external_gene_token_id",
              "HCT116_h5ad_column_0based", "HEK293T_h5ad_column_0based"), shared)
    write_tsv(out / "excluded_features.tsv",
              ("gene_id", "release_gene_name", "HCT116_status", "HEK293T_status"), excluded)
    candidate.preprocess.write_h5(out / "predictions.h5", arrays, attributes)
    candidate.write_json(out / "summary.json", summary)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
