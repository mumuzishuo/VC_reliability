# Step 35 · Inspect X-Atlas count storage and UMI denominators

Both Step 34 cohort audits passed the user's SHA256 checks. HCT116
job `3249703` verified 3,409,169 cells and HEK293T job `3249748` verified
4,534,299 cells. Every barcode matched, all audited label differences were
zero and all 1,088 candidate tasks met the cell/control rule in both
contexts. Step 33 job `3249654` supplies 6,637 shared expression columns.

Use one Slurm job to inspect both pinned Figshare v3 H5ADs. Record the
storage layout, shape, value dtype, chunking and compression for `X`,
available layers and `raw/X`. The job samples only `X` values. It handles
dense and CSR matrices for row inspection. Other layouts receive a review
status alongside their schema.

Select 32 equally spaced row offsets in each complete cell axis before
reading expression values. For each selected row, check finite nonnegative
integer values and valid unique sparse column entries. Sum counts across
all 38,606 stored expression columns and compare with that cell's
`obs/total_counts` using `rtol=1e-6`, `atol=1e-6`. Also record the sum over
the 6,637 shared columns to document the distinction between the UMI
denominator and the feature panel.

These fixed rows test the count representation and denominator. Full
matrix validation follows during the response scan. The source-derived
calibration, predictions and risk ordering remain the inputs established
by Steps 30 and 33. The audit computes row totals and count validity.
Task responses and prediction performance are calculated after protocol
freezing.

## Submit

```bash
cd "$HOME/VC_reliability_repo" &&
git pull --ff-only origin dev &&
mkdir -p logs/v01_xatlas_count_layout &&
sbatch slurm/step_35_xatlas_count_layout.slurm
```

The job uses one CPU, 4 GB and a one-hour limit. It reuses the Figshare
HTTPS range reader with a 1 GiB / 256-request budget per file. A range
exception retains a Slurm error log. Each new run gets its own job
directory. Each input refers to the verified Step 33 and Step 34 outputs.

```bash
vc_job_id=YOUR_JOB_ID
vc_out="qc/v01_xatlas_count_layout/job_$vc_job_id"
sacct -X -j "$vc_job_id" --format=JobID,State,ExitCode,Elapsed
sha256sum --quiet -c "$vc_out/SHA256SUMS" &&
  cat "$vc_out/summary.json"
```

Expect `COUNT_SAMPLES_CONFIRMED` if both files have supported layouts,
all 32 sampled rows meet the count checks and all row sums match the
recorded total UMIs. Inspect the schemas and `sampled_row_checks.tsv`
when the summary requests review. Count-layer changes require a versioned
record of the data-format reason.

After this count check, finalize and tag the external evaluation protocol
and its input bundle before building matched-control response matrices.
The protocol will use 1,088 tasks, 6,637 genes, the archived calibration
coefficients, the original risk order and the 871 retained-task flags.
Count row validity and denominators must also pass in the full scan.

## Archive the pending shared-axis and cohort reports

The following archive contains the HEK293T Step 32 crosswalk, Step 33
shared axis and the two full Step 34 cohort reports. It records the exact
HPC-generated files and logs under one SHA256 manifest.

```bash
(
  set -euo pipefail
  cd "$HOME/VC_reliability_repo"
  git pull --ff-only origin dev
  vc_hek=qc/v02_xatlas_gene_axis/job_3249583
  vc_axis=results/v01_xatlas_shared_gene_axis/job_3249654
  vc_hct=qc/v01_xatlas_cell_metadata/job_3249703
  vc_hek_cells=qc/v01_xatlas_cell_metadata/job_3249748
  sha256sum --quiet -c "$vc_hek/SHA256SUMS" "$vc_axis/SHA256SUMS" \
    "$vc_hct/SHA256SUMS" "$vc_hek_cells/SHA256SUMS"
  vc_files=(
    "$vc_hek"/{feature_h5ad_mapping.tsv,summary.json,code_commit.txt,SHA256SUMS}
    "$vc_axis"/{feature_axis.tsv,excluded_features.tsv,summary.json,code_commit.txt,SHA256SUMS}
    "$vc_hct"/{gem_control_counts.tsv,task_support.tsv,summary.json,code_commit.txt,SHA256SUMS}
    "$vc_hek_cells"/{gem_control_counts.tsv,task_support.tsv,summary.json,code_commit.txt,SHA256SUMS}
    logs/v02_xatlas_gene_axis/step32_3249583.out
    logs/v01_xatlas_shared_gene_axis/step33_3249654.out
    logs/v01_xatlas_cell_metadata/step34_3249703.out
    logs/v01_xatlas_cell_metadata/step34_3249748.out
  )
  vc_manifest=manifests/v01_xatlas_axis_cell_audits.sha256
  sha256sum -- "${vc_files[@]}" > "$vc_manifest"
  sha256sum --quiet -c "$vc_manifest"
  git add -- "${vc_files[@]}" "$vc_manifest"
  git diff --cached --check -- "${vc_files[@]}" "$vc_manifest"
  if ! git diff --cached --quiet -- "${vc_files[@]}" "$vc_manifest"; then
    git commit --only -m "qc: archive X-Atlas shared axis and verified cell cohorts" -- \
      "${vc_files[@]}" "$vc_manifest"
  fi
  git -c credential.helper= -c credential.username=mumuzishuo push origin dev
)
```

`predictions.h5` stays on the HPC and its checksum is retained in Step 33.
Figshare range audits have validated the accessed metadata bytes through
the checked transport. Full-file MD5 verification remains open for both
large H5ADs.

## Slow initial attempt · job 3250835

The user reported Slurm `RUNNING 0:0` at 33 min 53 sec. The latest stdout
was `Checking 32 fixed X rows` for HCT116 and stderr was empty. The
initial checker prints between cohorts. These logs establish the last
reported phase and do not identify the row or whether a network transfer
is currently active.

The original cached reader fetches aligned 4 MiB blocks. Reading distant
small rows can fetch substantially more data than the requested rows.
The retry entry point uses the original checks and row offsets with
adaptive ranges padded to 64 KiB boundaries. A large HDF5 read is fetched
in one request and cache hits reuse previous bytes. The byte/request
budgets, HTTPS range validation and ETag checks also apply to the retry.
Every uncached range prints its requested size, completion time and total
bytes received. Each row prints a start and read-complete marker.

The original scripts stay available for their recorded checksum chains.
The retry is in `16_retry_xatlas_count_layout.py`, uses a separate Slurm
entry point and writes to `qc/v02_xatlas_count_layout/job_<id>`.

First check the original job's current state.

```bash
sacct -X -j 3250835 --format=JobID,State,ExitCode,Elapsed
```

If it has completed, verify its existing output before launching a retry.
If it is still running, cancel that attempt and submit the retry.

```bash
scancel 3250835
cd "$HOME/VC_reliability_repo" &&
git pull --ff-only origin dev &&
mkdir -p logs/v02_xatlas_count_layout &&
sbatch slurm/step_35b_xatlas_count_layout.slurm
```

The retry covers both cell lines with the original 32 offsets per file.
The HDF5 layout and chunk sizes can still impose substantial reads. Use
the new progress log to determine the rate rather than assigning a fixed
duration from the small row count.

```bash
vc_job_id=YOUR_RETRY_JOB_ID
sacct -X -j "$vc_job_id" --format=JobID,State,ExitCode,Elapsed
tail -n 20 "logs/v02_xatlas_count_layout/step35b_$vc_job_id.out"
tail -n 20 "logs/v02_xatlas_count_layout/step35b_$vc_job_id.err"
vc_out="qc/v02_xatlas_count_layout/job_$vc_job_id"
if test -s "$vc_out/SHA256SUMS"; then
  sha256sum --quiet -c "$vc_out/SHA256SUMS" && cat "$vc_out/summary.json"
fi
```

## Request-limit failure · job 3250957

The user reported `FAILED 1:0` after 15 min 13 sec. The stderr ended with
`OSError: Count inspection reached the byte or request budget`. Stdout
showed `COUNT_RANGE_DONE 256` and 51,398,784 received bytes, followed by
the exception while reading HCT116 row 3,189,221. This identifies the
256-request cap as the stopping condition. The byte cap was 1 GiB.

The smaller-range retry inherited the metadata reader's 256-request
ceiling. That ceiling was insufficient for the full 32-row sparse count
audit. Version 03 sets the count reader's per-file request cap to 1,024.
The byte cap is 1 GiB per file and the Slurm limit is one hour. Requests
and byte-budget errors now report the corresponding limit and usage.
The audit uses the original fixed row offsets and count/UMI checks.

Submit the updated entry point with a new versioned output directory.

```bash
cd "$HOME/VC_reliability_repo" &&
git pull --ff-only origin dev &&
mkdir -p logs/v03_xatlas_count_layout &&
sbatch slurm/step_35b_xatlas_count_layout.slurm
```

```bash
vc_job_id=YOUR_NEW_JOB_ID
sacct -X -j "$vc_job_id" --format=JobID,State,ExitCode,Elapsed
tail -n 15 "logs/v03_xatlas_count_layout/step35b_$vc_job_id.out"
tail -n 15 "logs/v03_xatlas_count_layout/step35b_$vc_job_id.err"
vc_out="qc/v03_xatlas_count_layout/job_$vc_job_id"
if test -s "$vc_out/SHA256SUMS"; then
  sha256sum --quiet -c "$vc_out/SHA256SUMS" && cat "$vc_out/summary.json"
fi
```

Version 03 was tested with a simulated sequence exceeding 256 distinct
range requests. The old cap reproduced the observed failure, while the
new cap allowed the sequence. Separate checks exercise the 1,024-request
and byte limits. HPC results still require their own SHA256 and count
summary checks.

## Verified version 03 result · job 3251048

The user supplied Slurm `COMPLETED 0:0` in 30 min 18 sec, an empty stderr,
`XATLAS_COUNT_LAYOUT_AUDIT_COMPLETE 3251048` and a passing SHA256 check.
The final summary was `COUNT_SAMPLES_CONFIRMED`. Both contexts passed all
32 fixed-row checks, including row-sum agreement with `total_counts`.
HCT116 used 275 requests and 55,462,016 bytes. HEK293T used 277 requests
and 65,939,773 bytes. Both files used CSR storage with float32 counts and
int64 indices. Their feature count was 38,606; the shared evaluation axis
has 6,637 genes and SHA256
`e445b82dd8571387b158ac0e0d30f68ce21ad0e63b499d7192568077217ac1bd`.

The audit validated the sampled count representation and denominators.
Full matrix validation and whole-file MD5 remain pending. Continue with
[Step 36](step_36_freeze_xatlas_protocol.md) to prepare the hash-linked
external evaluation protocol and archive/tag the actual HPC outputs.
