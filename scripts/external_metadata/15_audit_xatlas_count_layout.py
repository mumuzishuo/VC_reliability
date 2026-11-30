#!/usr/bin/env python3
"""Inspect X-Atlas count storage and compare fixed row sums with total UMIs."""

import argparse
from importlib import import_module
import json
from pathlib import Path
import sys

import h5py
import numpy as np

cells = import_module("14_audit_xatlas_cell_metadata")
ROW_COUNT = 32
COUNT_PATH = "X"


def matrix_schema(item):
    if isinstance(item, h5py.Dataset):
        return {
            "layout": "dense", "shape": list(item.shape), "dtype": str(item.dtype),
            "chunks": item.chunks, "compression": item.compression,
        }
    encoding = item.attrs.get("encoding-type", item.attrs.get("h5sparse_format", "unknown"))
    if isinstance(encoding, bytes):
        encoding = encoding.decode("utf-8")
    shape = item.attrs.get("shape", item.attrs.get("h5sparse_shape", ()))
    return {
        "layout": encoding, "shape": [int(n) for n in shape],
        "arrays": {
            name: {"shape": list(item[name].shape), "dtype": str(item[name].dtype),
                   "chunks": item[name].chunks, "compression": item[name].compression}
            for name in ("data", "indices", "indptr") if name in item
        },
    }


def read_row(matrix, layout, row, n_columns):
    if layout == "dense":
        return np.arange(n_columns), matrix[row, :]
    cells.require(matrix["indptr"].shape[0] == matrix.attrs.get(
        "shape", matrix.attrs.get("h5sparse_shape")
    )[0] + 1, "CSR pointer length differs from the row count")
    start, stop = matrix["indptr"][row:row + 2]
    cells.require(0 <= start <= stop <= matrix["data"].shape[0]
                  == matrix["indices"].shape[0], "Invalid CSR pointers or data lengths")
    return matrix["indices"][int(start):int(stop)], matrix["data"][int(start):int(stop)]


def inspect_file(handle, cohort, feature_columns):
    cells.require(cohort["obs_rows"] > 0, "Expected a nonempty verified cell cohort")
    index = handle["var"].attrs["_index"]
    if isinstance(index, bytes):
        index = index.decode("utf-8")
    n_columns = len(handle["var"][index])
    paths = [COUNT_PATH]
    if "layers" in handle:
        paths.extend("layers/" + name for name in handle["layers"])
    if "raw/X" in handle:
        paths.append("raw/X")
    schemas = {path: matrix_schema(handle[path]) for path in paths}
    schema = schemas[COUNT_PATH]
    rows = np.linspace(0, cohort["obs_rows"] - 1,
                       min(ROW_COUNT, cohort["obs_rows"]), dtype=np.int64)
    report = {
        "count_path": COUNT_PATH, "matrix_candidates": schemas,
        "sampled_row_offsets_0based": rows.tolist(),
        "selection_rule": "up to 32 equally spaced row offsets; fixed before reading X values",
        "full_matrix_validated": False,
    }
    cells.require(schema["shape"] == [cohort["obs_rows"], n_columns],
                  "X dimensions disagree with the verified cell and feature axes")
    cells.require(len(feature_columns) == len(set(feature_columns))
                  and all(0 <= col < n_columns for col in feature_columns),
                  "Shared features have repeated or out-of-range columns")
    if schema["layout"] not in ("dense", "csr", "csr_matrix"):
        report.update(status="COUNT_LAYOUT_REVIEW_NEEDED", n_rows_checked=0)
        return report, []

    shared = np.zeros(n_columns, dtype=bool)
    shared[feature_columns] = True
    totals = cells.Column(handle["obs"], "total_counts")
    cells.require(totals.size == cohort["obs_rows"], "UMI metadata length differs")
    records = []
    print(f"Checking {len(rows)} fixed X rows", flush=True)
    for row in rows:
        indices, values = read_row(handle[COUNT_PATH], schema["layout"], int(row), n_columns)
        cells.require(np.issubdtype(indices.dtype, np.integer)
                      and np.all((0 <= indices) & (indices < n_columns)),
                      "Invalid CSR column indices")
        nonnegative = bool(np.all(np.isfinite(values) & (values >= 0)))
        integral = nonnegative and bool(np.all(np.abs(values - np.rint(values)) <= 1e-6))
        unique = len(np.unique(indices)) == len(indices)
        umi = float(totals.read(int(row), int(row) + 1)[0])
        total = float(np.sum(values, dtype=np.float64))
        good_umi = bool(np.isfinite(umi) and umi > 0)
        match = good_umi and bool(np.isclose(total, umi, rtol=1e-6, atol=1e-6))
        common_total = float(np.sum(values[shared[indices]], dtype=np.float64))
        records.append((
            int(row), umi, total if np.isfinite(total) else None,
            common_total if np.isfinite(common_total) else None,
            nonnegative, integral, unique, match,
        ))

    report.update(
        status="COUNT_SAMPLE_CONFIRMED" if all(all(row[4:]) for row in records)
        else "COUNT_VALUES_REVIEW_NEEDED",
        n_rows_checked=len(records),
        n_rows_with_finite_nonnegative_counts=sum(row[4] for row in records),
        n_rows_with_integer_counts=sum(row[5] for row in records),
        n_rows_with_unique_column_entries=sum(row[6] for row in records),
        n_rows_matching_total_umis=sum(row[7] for row in records),
        n_shared_features=len(feature_columns),
    )
    return report, records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--feature-axis", required=True, type=Path)
    parser.add_argument("--hct116-qc", required=True, type=Path)
    parser.add_argument("--hek293t-qc", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    cells.require(not args.output_dir.exists(), f"Use a new output directory: {args.output_dir}")
    features = cells.read_tsv(args.feature_axis)
    cells.require(features and len({row["gene_id"] for row in features}) == len(features),
                  "Empty or repeated shared feature IDs")
    catalog = json.loads((cells.CATALOG / "xatlas_figshare_article.json").read_text(encoding="utf-8"))
    cells.require(catalog["doi"] == cells.DOI, "Unexpected Figshare release")
    assets = {asset["name"]: asset for asset in catalog["files"]}
    reports, records = [], []
    for cell_line, qc_dir in (("HCT116", args.hct116_qc), ("HEK293T", args.hek293t_qc)):
        cohort = json.loads((qc_dir / "summary.json").read_text(encoding="utf-8"))
        cells.require(cohort["cell_line"] == cell_line and cohort["cell_cohort_confirmed"]
                      and cohort["status"] == "CELL_METADATA_CONFIRMED",
                      f"{cell_line} full cell metadata must be confirmed")
        asset = assets[f"{cell_line}_filtered_dual_guide_cells.h5ad"]
        cells.require(cohort["figshare_doi"] == catalog["doi"]
                      and cohort["h5ad_file_id"] == asset["id"]
                      and cohort["h5ad_size_bytes"] == asset["size"]
                      and cohort["published_md5"] == asset["supplied_md5"],
                      f"{cell_line} count and cell sources differ")
        columns = [int(row[f"{cell_line}_h5ad_column_0based"]) for row in features]
        print(f"Inspecting {cell_line} count layout", flush=True)
        with cells.open_h5ad(None, asset) as (handle, provenance):
            report, row_checks = inspect_file(handle, cohort, columns)
        reports.append(dict(
            cell_line=cell_line, figshare_file_id=asset["id"],
            cell_metadata_summary_sha256=cells.guides.design.digest(qc_dir / "summary.json"),
            **report, **provenance,
        ))
        records.extend((cell_line, *row) for row in row_checks)
        print(f"{cell_line}: {report['status']}", flush=True)

    summary = {
        "status": "COUNT_SAMPLES_CONFIRMED" if all(
            row["status"] == "COUNT_SAMPLE_CONFIRMED" for row in reports
        ) else "COUNT_REVIEW_NEEDED",
        "figshare_doi": catalog["doi"], "cohorts": reports,
        "feature_axis_sha256": cells.guides.design.digest(args.feature_axis),
        "python_version": sys.version.split()[0], "numpy_version": np.__version__,
        "h5py_version": h5py.__version__,
    }
    args.output_dir.mkdir(parents=True, exist_ok=False)
    cells.guides.design.write_table(
        args.output_dir / "sampled_row_checks.tsv",
        ("cell_line", "h5ad_row_0based", "obs_total_counts", "X_row_sum",
         "shared_feature_count_sum", "finite_nonnegative", "integer_counts",
         "unique_column_entries", "matches_total_umis"),
        records,
    )
    text = json.dumps(summary, indent=2, allow_nan=False)
    (args.output_dir / "summary.json").write_text(text + "\n", encoding="utf-8")
    print(text, flush=True)


if __name__ == "__main__":
    main()
