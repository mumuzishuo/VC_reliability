#!/usr/bin/env python3
"""Reconcile all cells in one X-Atlas H5AD obs table with its guide calls."""

import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
import gzip
from importlib import import_module
import json
from pathlib import Path
import sys

import h5py
import numpy as np

guides = import_module("05_xatlas_observed_support")
ranges = import_module("13_xatlas_obs_range")
CATALOG = Path("metadata/v01_external_catalog")
CELL_LINES = ("HCT116", "HEK293T")
CHUNK_ROWS = 50_000
DOI = "10.25452/figshare.plus.29190726.v3"
FIELDS = ("sample", "guide_target", "gene_target", "num_features",
          "pass_guide_filter", "total_counts")
MISMATCHES = ("sample_mismatches", "guide_pair_mismatches", "target_label_mismatches",
              "invalid_guide_counts", "failed_guide_filter", "invalid_total_counts")


def require(check, message):
    if not check:
        raise ValueError(message)


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def target_matches(label, target_id, symbol):
    label = str(label).strip()
    if target_id == guides.CONTROL:
        return label.casefold() == symbol.casefold()
    return label == symbol


def read_guide_calls(path, library, cell_line):
    """Index verified guide labels by full barcode, retaining one entry per cell."""
    cells, pairs = {}, {}
    prefix = cell_line + "_"
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        require(tuple(next(reader, ())) == guides.HEADER, "Unexpected guide call schema")
        for barcode, num_guides, call, _, label, passed in reader:
            part, _, sample = barcode.partition("-")
            require(part and sample.startswith(prefix) and len(sample) > len(prefix)
                    and barcode not in cells, f"Invalid or repeated barcode at line {reader.line_num}")
            require(num_guides.strip() == "2" and passed.strip().lower() in ("true", "1"),
                    f"Invalid dual-guide call at line {reader.line_num}")
            if call not in pairs:
                pair = guides.pair_key(call)
                require(pair in library, f"Unknown guide pair at line {reader.line_num}")
                target_id, symbol = library[pair]
                pairs[call] = pair, target_id, symbol
            _, target_id, symbol = pairs[call]
            require(target_matches(label, target_id, symbol),
                    f"Guide call target differs from library at line {reader.line_num}")
            cells[barcode] = pairs[call]
    return cells


def decoded(dataset):
    return dataset.asstr() if h5py.check_string_dtype(dataset.dtype) is not None else dataset


class Column:
    """Read slices of direct values or AnnData categorical values."""

    def __init__(self, obs, name):
        item = obs[name]
        categories = None
        if isinstance(item, h5py.Group):
            categories, item = item["categories"], item["codes"]
        elif "categories" in item.attrs:
            categories = obs.file[item.attrs["categories"]]
        elif "__categories" in obs and name in obs["__categories"]:
            categories = obs["__categories"][name]
        require(item.ndim == 1, f"Expected a one-dimensional obs column for {name}")
        self.size = item.shape[0]
        self.values = decoded(item)
        self.categories = (np.append(np.asarray(decoded(categories)[:], dtype=object), None)
                           if categories is not None else None)

    def read(self, start, stop):
        values = self.values[start:stop]
        if self.categories is None:
            return values
        require(np.issubdtype(values.dtype, np.integer)
                and np.all((-1 <= values) & (values < len(self.categories) - 1)),
                "Invalid obs category codes")
        return self.categories[values]


def compare_obs(obs, guide_cells, tasks):
    index_name = obs.attrs["_index"]
    if isinstance(index_name, bytes):
        index_name = index_name.decode("utf-8")
    names = (index_name, *FIELDS)
    readers = [Column(obs, name) for name in names]
    n_obs = readers[0].size
    require(n_obs > 0 and all(reader.size == n_obs for reader in readers),
            "Unexpected obs column lengths")

    counts = Counter(dict.fromkeys(("matched_barcodes", "duplicate_obs_barcodes",
                                   "invalid_obs_barcodes", "verified_cells", *MISMATCHES), 0))
    obs_only = set()
    cells, controls, task_gems = Counter(), Counter(), defaultdict(Counter)
    for start in range(0, n_obs, CHUNK_ROWS):
        block = [reader.read(start, start + CHUNK_ROWS) for reader in readers]
        totals = np.asarray(block[-1], dtype=np.float64)
        block[-1] = np.isfinite(totals) & (totals > 0)
        for barcode, sample, call, label, n_guides, passed, valid_total in zip(*block):
            if not isinstance(barcode, str) or not barcode:
                counts["invalid_obs_barcodes"] += 1
                continue
            if barcode not in guide_cells:
                counts["duplicate_obs_barcodes"] += barcode in obs_only
                obs_only.add(barcode)
                continue
            detail = guide_cells[barcode]
            if detail is None:
                counts["duplicate_obs_barcodes"] += 1
                continue
            guide_cells[barcode] = None
            counts["matched_barcodes"] += 1
            pair, target_id, symbol = detail
            failed = (
                sample != barcode.partition("-")[2],
                guides.pair_key(str(call)) != pair,
                not target_matches(label, target_id, symbol),
                n_guides not in (2, "2"),
                str(passed).strip().lower() not in ("true", "1"),
                not valid_total,
            )
            for name, mismatch in zip(MISMATCHES, failed):
                counts[name] += int(mismatch)
            if any(failed):
                continue
            counts["verified_cells"] += 1
            cells[sample] += 1
            if target_id == guides.CONTROL:
                controls[sample] += 1
            elif target_id in tasks:
                task_gems[target_id][sample] += 1
        if start == 0 or (start + CHUNK_ROWS) % 500_000 == 0 or start + CHUNK_ROWS >= n_obs:
            print(f"Scanned {min(start + CHUNK_ROWS, n_obs):,}/{n_obs:,} obs rows", flush=True)

    counts.update(obs_rows=n_obs, obs_only_barcodes=len(obs_only),
                  guide_only_barcodes=len(guide_cells) - counts["matched_barcodes"])
    return counts, cells, controls, task_gems


@contextmanager
def open_h5ad(local_path, asset):
    if local_path is not None:
        require(local_path.stat().st_size == asset["size"], "Local H5AD has the wrong size")
        print("Verifying local H5AD MD5", flush=True)
        require(guides.design.md5_digest(local_path) == asset["supplied_md5"],
                "Local H5AD differs from the published MD5")
        with h5py.File(local_path, "r") as handle:
            yield handle, {"transport": "local", "full_file_md5_verified": True}
        return

    url = f"https://api.figshare.com/v2/file/download/{asset['id']}"
    provenance = {"transport": "https_range", "full_file_md5_verified": False,
                  "range_budget_bytes": ranges.CachedRangeReader.MAX_BYTES}
    with ranges.CachedRangeReader(url, asset["size"]) as source:
        with h5py.File(source, "r") as handle:
            yield handle, provenance
        provenance.update(range_requests=source.requests, remote_bytes_read=source.bytes_read,
                          etag_present=source.etag is not None)


def compare_support(cells, controls, task_gems, expected_gems, tasks, cell_line):
    gem_rows = []
    for sample in sorted(cells.keys() | expected_gems.keys()):
        expected_cells, expected_controls = expected_gems.get(sample, (0, 0))
        gem_rows.append((sample, cells[sample], expected_cells,
                         controls[sample], expected_controls))

    task_rows = []
    for target_id, previous_support in tasks.items():
        counts = task_gems[target_id]
        supported = sum(n for sample, n in counts.items()
                        if controls[sample] >= guides.CONTROL_DIAGNOSTIC)
        task_rows.append((target_id, cell_line, sum(counts.values()), supported, previous_support))
    return gem_rows, task_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cell-line", required=True, choices=CELL_LINES)
    parser.add_argument("--candidate-tasks", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--h5ad", type=Path, help="Optional local copy of the Figshare H5AD")
    args = parser.parse_args()
    out, cell_line = args.output_dir, args.cell_line
    require(not out.exists(), f"Use a new output directory: {out}")
    record = json.loads((CATALOG / "xatlas_figshare_article.json").read_text(encoding="utf-8"))
    require(record["doi"] == DOI, "Expected the pinned Figshare v3 record")
    assets = {item["name"]: item for item in record["files"]}
    asset = assets[f"{cell_line}_filtered_dual_guide_cells.h5ad"]
    guide_asset = assets[f"{cell_line}_filtered_guide_calls_per_cell.csv.gz"]
    qc = Path(f"qc/v01_xatlas_{cell_line.lower()}_observed")
    guide_summary = json.loads((qc / "summary.json").read_text(encoding="utf-8"))
    require(guide_summary["cell_line"] == cell_line and guide_summary["status"] == "GUIDE_METADATA_ONLY",
            "Unexpected guide QC summary")
    gem_table = read_tsv(qc / "gem_control_counts.tsv")
    expected_gems = {row["gem"]: (int(row["guide_csv_cells"]), int(row["non_targeting_cells"]))
                     for row in gem_table}
    require(len(expected_gems) == len(gem_table), "Repeated GEM in guide QC table")
    rows = [row for row in read_tsv(args.candidate_tasks) if row["include_in_candidate"] == "1"]
    tasks = {row["target_gene_id"]: int(row[f"{cell_line}_cells_ge30_controls"]) for row in rows}
    require(tasks and len(tasks) == len(rows), "Empty or duplicate candidate tasks")

    print(f"Indexing {cell_line} guide CSV", flush=True)
    library = guides.read_library(CATALOG / "guide_library.csv")
    calls = read_guide_calls(CATALOG / guide_asset["name"], library, cell_line)
    require(len(calls) == guide_summary["unique_cells_in_guide_csv"],
            "Guide row count differs from the previous audit")
    print(f"Comparing {cell_line} obs to {len(calls):,} guide calls", flush=True)
    with open_h5ad(args.h5ad, asset) as (handle, provenance):
        counts, cells, controls, task_gems = compare_obs(handle["obs"], calls, tasks)
    gem_rows, task_rows = compare_support(cells, controls, task_gems, expected_gems, tasks, cell_line)
    changed_gems = sum(n != expected_n or c != expected_c for _, n, expected_n, c, expected_c in gem_rows)
    changed_tasks = sum(n != expected for _, _, _, n, expected in task_rows)
    eligible = sum(n >= guides.MIN_TASK_CELLS for _, _, _, n, _ in task_rows)
    confirmed = (counts["verified_cells"] == counts["obs_rows"] == len(calls)
                 and changed_gems == changed_tasks == 0 and eligible == len(tasks))
    summary = {
        "status": "CELL_METADATA_CONFIRMED" if confirmed else "CELL_METADATA_REVIEW_NEEDED",
        "cell_line": cell_line, "cell_cohort_confirmed": confirmed, "figshare_doi": DOI,
        "h5ad_file_id": asset["id"], "h5ad_size_bytes": asset["size"],
        "published_md5": asset["supplied_md5"], "guide_csv_file_id": guide_asset["id"],
        "guide_csv_rows": len(calls), **counts,
        "verified_gems": len(cells), "non_targeting_cells": sum(controls.values()),
        "gems_with_lt30_controls": sum(controls[sample] < guides.CONTROL_DIAGNOSTIC for sample in cells),
        "gems_with_changed_counts": changed_gems, "n_candidate_tasks": len(tasks),
        "n_tasks_ge30_cells_in_gems_ge30_controls": eligible,
        "n_tasks_with_changed_support": changed_tasks,
        "python_version": sys.version.split()[0], "h5py_version": h5py.__version__, **provenance,
    }
    out.mkdir(parents=True, exist_ok=False)
    guides.design.write_table(
        out / "gem_control_counts.tsv",
        ("sample", "verified_cells", "guide_csv_cells", "verified_controls", "guide_csv_controls"),
        gem_rows,
    )
    guides.design.write_table(
        out / "task_support.tsv",
        ("target_gene_id", "cell_line", "verified_cells", "verified_cells_in_gems_ge30_controls",
         "step30_cells_in_gems_ge30_controls"),
        task_rows,
    )
    report = json.dumps(summary, indent=2)
    (out / "summary.json").write_text(report + "\n", encoding="utf-8")
    print(report, flush=True)


if __name__ == "__main__":
    main()
