# Step 34 · Reconcile X-Atlas expression cells and guide metadata

Step 33 job `3249654` passed SHA256. It recorded 1,088 candidate tasks,
6,637 shared expression genes, zero different column offsets between the
two H5ADs, and 871 retained flags. `MKKS` (`ENSG00000125863`) was the only
excluded expression gene.

Join each published H5AD `obs` row to its guide CSV by the full barcode
including the sample suffix. Count duplicate and unmatched barcodes in
both directions. For each matching barcode, verify the GEM sample label,
unordered guide pair, published gene label, two-guide count, passing guide
filter and positive finite total UMI metadata. The guide library identifies
the target Ensembl ID and non-targeting controls. The release uses sample
to identify a GEM capture batch.
[X-Atlas author data card](https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion/blob/main/README.md)

Compare verified cells and non-targeting controls by GEM with the guide
audit. Recount each candidate in GEMs with at least 30 controls. Require
one verified expression row per guide CSV barcode and exact agreement with
the earlier GEM and task-support counts for a confirmed cohort. Record
differences before reconsidering any task's eligibility.

The default job reads `obs` from the pinned Figshare v3 file using the
previously validated HTTPS range route. The cache uses 4 MiB blocks with
a 1 GiB / 256-request limit per file. It parses cell metadata only. The
full-file MD5 is checked when a local H5AD is supplied. An unsuccessful
range read leaves a Slurm error log. Use an existing complete local
H5AD with the optional second argument if range access fails.

## Run HCT116 first

```bash
cd "$HOME/VC_reliability_repo" &&
git pull --ff-only origin dev &&
mkdir -p logs/v01_xatlas_cell_metadata &&
sbatch slurm/step_34_xatlas_cell_metadata.slurm HCT116
```

The job uses one CPU, 8 GB and a one-hour limit. It reads a full cohort of
3,409,169 cells if the audited row counts hold. The reference guide counts
are 109 GEMs, 165,777 non-targeting cells and 1,088 qualifying candidate
tasks. After verifying HCT116, use the same job with `HEK293T` for the
second context.

```bash
vc_job_id=YOUR_JOB_ID
vc_out="qc/v01_xatlas_cell_metadata/job_$vc_job_id"
sacct -X -j "$vc_job_id" --format=JobID,State,ExitCode,Elapsed
sha256sum --quiet -c "$vc_out/SHA256SUMS" && cat "$vc_out/summary.json"
```

Inspect `cell_cohort_confirmed`, barcode differences, per-field discrepancies,
and `n_tasks_with_changed_support`. `gem_control_counts.tsv` and
`task_support.tsv` record the cell/control and eligible-task counts. The
two audits must pass before freezing the full external evaluation protocol.
Retain the Step 30 source calibration and Step 33 prediction/risk order.

## Archive the Step 33 HPC output

```bash
(
  set -euo pipefail
  cd "$HOME/VC_reliability_repo"
  git pull --ff-only origin dev
  vc_axis=results/v01_xatlas_shared_gene_axis/job_3249654
  vc_manifest=manifests/v01_xatlas_shared_gene_axis_3249654.sha256
  vc_files=("$vc_axis"/{feature_axis.tsv,excluded_features.tsv,summary.json,code_commit.txt,SHA256SUMS}
            logs/v01_xatlas_shared_gene_axis/step33_3249654.out)
  sha256sum --quiet -c "$vc_axis/SHA256SUMS"
  sha256sum -- "${vc_files[@]}" > "$vc_manifest"
  sha256sum --quiet -c "$vc_manifest"
  git add -- "${vc_files[@]}" "$vc_manifest"
  git diff --cached --check -- "${vc_files[@]}" "$vc_manifest"
  git commit --only -m "results: archive shared X-Atlas gene axis job 3249654" -- \
    "${vc_files[@]}" "$vc_manifest"
  git -c credential.helper= -c credential.username=mumuzishuo push origin dev
)
```

The aligned `predictions.h5` stays on the HPC. Its SHA256 is in the
archived run manifest.
