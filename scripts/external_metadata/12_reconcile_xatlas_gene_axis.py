#!/usr/bin/env python3
"""Resolve the released X-Atlas var labels against its pinned feature dictionary."""

import argparse
from collections import Counter, defaultdict
import csv
from importlib import import_module
import json
from pathlib import Path
import sys

import h5py

probe = import_module("11_probe_xatlas_gene_axis")
dictionary = import_module("03_xatlas_expression_overlap")


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def read_dictionary(path, parameters):
    digest = dictionary.digest(path)
    if (digest != parameters["gene_metadata_sha256"]
            or path.stat().st_size != parameters["gene_metadata_size_bytes"]):
        raise ValueError("Gene metadata must match the audited author Parquet")
    records, arrow_version, n_rows = dictionary.read_external(path)
    by_id = {}
    by_name = defaultdict(list)
    tokens = set()
    for row in records:
        gene_id = row["ensembl_id"]
        name = row["gene_name"] or ""
        token_text = str(row["gene_token_id"])
        if not gene_id or gene_id in by_id or not token_text.isdecimal():
            raise ValueError("Invalid or duplicated identifier in the author dictionary")
        token = int(token_text)
        if token in tokens:
            raise ValueError("A token maps to multiple dictionary rows")
        tokens.add(token)
        by_id[gene_id] = (name, token)
        if name:
            by_name[name].append(gene_id)
    if len(by_id) != n_rows:
        raise ValueError("Dictionary row count mismatch")
    return by_id, by_name, digest, arrow_version


def resolve(labels, candidates, by_id, by_name):
    """Return one row per candidate, in the supplied axes' order."""
    locations = defaultdict(list)
    ambiguous = set()
    dispositions = Counter()
    for column, label in enumerate(labels):
        if probe.ENSEMBL.fullmatch(label):
            if label not in by_id:
                dispositions["id_absent_from_dictionary"] += 1
                continue
            possible_ids = {label, *by_name.get(label, ())}
            method = "literal_ensembl_id"
        elif dictionary.ENSEMBL_VERSION.fullmatch(label):
            dispositions["versioned_index_label"] += 1
            continue
        else:
            possible_ids = by_name.get(label, ())
            method = "unique_release_gene_name"

        if not possible_ids:
            dispositions["unrecognized_index_label"] += 1
        elif len(possible_ids) > 1:
            ambiguous.update(possible_ids)
            dispositions["ambiguous_index_label"] += 1
        else:
            gene_id = next(iter(possible_ids))
            locations[gene_id].append((column, label, method))
            dispositions[method] += 1

    rows = []
    mapped = Counter()
    for gene_id in candidates:
        name, token = by_id[gene_id]
        matches = locations.get(gene_id, [])
        if gene_id in ambiguous:
            status = "ambiguous_label"
        elif len(matches) > 1:
            status = "multiple_columns"
        elif not matches:
            status = "missing"
        else:
            status = "mapped"

        column, label, method = matches[0] if status == "mapped" else ("", "", "")
        if method:
            mapped[method] += 1
        rows.append((gene_id, name, token, column, label, method, status))

    uniquely_mapped = {gene_id: cols[0][0] for gene_id, cols in locations.items()
                       if len(cols) == 1 and gene_id not in ambiguous}
    diagnostics = {
        "index_label_counts": dict(sorted(dispositions.items())),
        "n_dictionary_ids_with_one_unambiguous_column": len(uniquely_mapped),
        "full_index_dictionary_bijection": len(uniquely_mapped) == len(labels) == len(by_id),
        "n_unambiguous_index_labels_equal_to_release_name": sum(
            labels[column] == by_id[gene_id][0] for gene_id, column in uniquely_mapped.items()
        ),
        "n_unambiguous_columns_equal_to_token": sum(
            column == by_id[gene_id][1] for gene_id, column in uniquely_mapped.items()
        ),
        "n_dictionary_duplicate_gene_names": sum(len(ids) > 1 for ids in by_name.values()),
        "n_duplicated_raw_index_labels": sum(n > 1 for n in Counter(labels).values()),
        "candidate_mapping_methods": dict(sorted(mapped.items())),
        "candidate_status_counts": dict(sorted(Counter(row[-1] for row in rows).items())),
    }
    return rows, diagnostics


def verify_direct_anchors(anchor_dir, labels, candidates, current):
    summary = json.loads((anchor_dir / "summary.json").read_text(encoding="utf-8"))
    for key in ("file_id", "file_bytes", "published_md5", "cell_line", "feature_axis_sha256",
                "var_index", "n_var_rows"):
        if current[key] != summary[key]:
            raise ValueError(f"The Step 31 probe input differs for {key}")
    if summary["var_identifier_field_used"] != current["var_index"]:
        raise ValueError("Step 31 anchors were not taken from the same var index")
    rows = read_tsv(anchor_dir / "feature_h5ad_mapping.tsv")
    if [r["gene_id"] for r in rows] != candidates:
        raise ValueError("Step 31 map and candidate axes differ")
    direct = [r for r in rows if r["status"] == "exact"]
    if not direct or len(direct) != summary["n_exact_unique"]:
        raise ValueError("The archived Step 31 exact match count differs")
    for row in direct:
        column = int(row["h5ad_column_0based"])
        if not 0 <= column < len(labels) or labels[column] != row["gene_id"]:
            raise ValueError(f"The Step 31 column changed for {row['gene_id']}")
    return len(direct)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cell-line", required=True, choices=("HCT116", "HEK293T"))
    parser.add_argument("--features", required=True, type=Path)
    parser.add_argument("--gene-metadata", required=True, type=Path)
    parser.add_argument("--dictionary-parameters", required=True, type=Path)
    parser.add_argument("--anchor-dir", type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    if args.output_dir.exists():
        raise FileExistsError(args.output_dir)

    parameters = json.loads(args.dictionary_parameters.read_text(encoding="utf-8"))
    by_id, by_name, metadata_digest, arrow_version = read_dictionary(args.gene_metadata, parameters)
    features = read_tsv(args.features)
    candidates = [row["gene_id"] for row in features]
    if len(candidates) != 6638 or len(set(candidates)) != 6638:
        raise ValueError("Expected the 6,638 distinct Step 30 genes")
    for row in features:
        gene_id = row["gene_id"]
        if gene_id not in by_id or int(row["external_gene_token_id"]) != by_id[gene_id][1]:
            raise ValueError(f"Step 30 and dictionary token differ for {gene_id}")

    record = json.loads(probe.CATALOG.read_text(encoding="utf-8"))
    if record["doi"] != "10.25452/figshare.plus.29190726.v3":
        raise ValueError("Expected the pinned Figshare v3 record")
    filename = f"{args.cell_line}_filtered_dual_guide_cells.h5ad"
    asset = next(item for item in record["files"] if item["name"] == filename)
    url = f"https://api.figshare.com/v2/file/download/{asset['id']}"
    print(f"Reading {args.cell_line} var index from Figshare file {asset['id']}", flush=True)
    with probe.ranges.RangeReader(url, asset["size"]) as source:
        with h5py.File(source, "r") as handle:
            var = handle["var"]
            index_name = var.attrs["_index"]
            if isinstance(index_name, bytes):
                index_name = index_name.decode("utf-8")
            labels = probe.legacy.column(var, index_name)
        n_requests, n_bytes = source.requests, source.bytes_read

    report = {
        "cell_line": args.cell_line, "figshare_doi": record["doi"],
        "file_id": asset["id"], "file_bytes": asset["size"], "published_md5": asset["supplied_md5"],
        "source_url": url, "var_index": index_name, "n_var_rows": len(labels),
        "n_dictionary_rows": len(by_id), "gene_metadata_sha256": metadata_digest,
        "feature_axis_sha256": dictionary.digest(args.features),
        "range_requests": n_requests, "remote_bytes_read": n_bytes,
        "python_version": sys.version.split()[0], "h5py_version": h5py.__version__,
        "pyarrow_version": arrow_version,
        "mapping_rule": "Literal exact Ensembl ID or exact unique release gene name. "
                        "Require one unambiguous H5AD column per mapped candidate.",
    }
    if args.anchor_dir:
        report["n_step31_direct_anchors_verified"] = verify_direct_anchors(
            args.anchor_dir, labels, candidates, report
        )
    rows, diagnostics = resolve(labels, candidates, by_id, by_name)
    n_mapped = diagnostics["candidate_status_counts"].get("mapped", 0)
    report.update(
        status="ALL_CANDIDATE_COLUMNS_MAPPED" if n_mapped == len(candidates)
        else "CANDIDATE_AXIS_REVIEW_NEEDED",
        n_candidate_genes=len(candidates), n_mapped=n_mapped,
        n_unresolved=len(candidates) - n_mapped, **diagnostics,
    )
    args.output_dir.mkdir(parents=True, exist_ok=False)
    with (args.output_dir / "feature_h5ad_mapping.tsv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("gene_id", "release_gene_name", "gene_token_id", "h5ad_column_0based",
                         "h5ad_index_label", "mapping_method", "status"))
        writer.writerows(rows)
    summary = json.dumps(report, indent=2)
    (args.output_dir / "summary.json").write_text(summary + "\n", encoding="utf-8")
    print(summary, flush=True)


if __name__ == "__main__":
    main()
