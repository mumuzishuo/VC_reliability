# Step 36 · Prepare and tag the X-Atlas external protocol

Step 35 job `3251048` completed with Slurm `COMPLETED 0:0` in 30 min
18 sec and the user supplied a passing SHA256 check. Both `X` arrays
are CSR matrices with float32 values and int64 indices. Each context's
32 fixed rows passed the finite, nonnegative, integer-count and unique
column checks, and all row sums matched `obs/total_counts`.

| Context | Cells | Stored columns | Sampled rows passing | Range requests | Bytes received |
| --- | ---: | ---: | ---: | ---: | ---: |
| HCT116 | 3,409,169 | 38,606 | 32 / 32 | 275 | 55,462,016 |
| HEK293T | 4,534,299 | 38,606 | 32 / 32 | 277 | 65,939,773 |

The count samples support the normalization in the candidate protocol.
Full matrix validation and whole-file MD5 verification remain pending.
The response scan must validate count rows and their UMI denominators.

## Bundle contents

`configs/v01_xatlas_external_protocol.json` fixes the two evaluation
contexts, 1,088 tasks, 6,637 genes, original calibration coefficients,
primary risk score and the archived 871-task retention mask. HCT116 is
primary and HEK293T is a second context from the same study.

The preparation job reads the local prediction H5 and audit reports.
It verifies their recorded hashes, task and feature order, calibrated
scalars, observed cell support, and retention flags against the archived
risk/tie ordering. It writes the task axis, feature axis, exclusions,
risk-policy table and hash-linked protocol. The prediction H5 is pinned
by its existing SHA256 and path.

`EXTERNAL_PROTOCOL_BUNDLE_PREPARED` indicates that the bundle passed these
checks. Archive the actual files and create the protocol tag before
constructing target responses. The scoring implementation must follow
the versioned specification and pass synthetic checks before evaluation.

## Evaluation specification

For each cell, use natural `log1p(10000 * X / obs_total_counts)`. For a
task, subtract the mean of GEM-specific non-targeting means weighted by
that task's cell proportions in each GEM. The primary response uses GEMs
with at least 30 controls and tasks with at least 30 eligible cells.
Apply the same task and feature axes in both contexts.

Score zero, paired raw, paired calibrated, common raw and common calibrated
predictions. Compute a task's MSE across all frozen genes and
`D = paired_calibrated_MSE - zero_response_MSE`. Report equal-task
mean/median errors, fraction `D > 0` and aggregate gain
`1 - mean_model_MSE / mean_zero_MSE`. Report Pearson, Spearman and cosine
on defined tasks with the corresponding defined counts.

For each risk score, report Spearman versus MSE and D, AUROC and average
precision for `D > 0`, with failure prevalence. The primary 80-percent
policy uses the archived mask and falls back to zero for the remaining
tasks. Compare its all-task MSE with always predicting, always zero and
`coverage * mean_prediction_MSE + (1 - coverage) * mean_zero_MSE` for
random retention at the same coverage. Report retained-only errors as
additional summaries.

Retrieval uses cosine on delta responses, the same eligible task cohort
and actual candidate count for chance references. Report Top-1, Top-5,
Top-10 and reciprocal rank. The JSON fixes zero-norm handling and tied
score credit. Bootstrap 1,000 paired task samples and run 1,000 within
context task-label permutations using seed 20261127. Bootstrap intervals
condition on the observed contexts and their shared control estimates.
Use 10 balanced split-half repeats within perturbation/GEM groups, with
controls split within GEM. Report support and undefined half estimates.

Cell-support strata use the predeclared 30, 50, 100 and 200 boundaries.
Measured response-strength quintiles are descriptive. Check the
preidentified multiple-guide-pair subgroup and low-control-GEM sensitivity.
GEMs support control matching. Independent biological replicate
provenance remains unresolved.

## Prepare the local bundle

```bash
cd "$HOME/VC_reliability_repo" &&
git pull --ff-only origin dev &&
mkdir -p logs/v01_xatlas_protocol_freeze &&
sbatch slurm/step_36_freeze_xatlas_protocol.slurm
```

The job uses one CPU and 2 GB with a ten-minute limit. Its inputs are
local reports and the archived prediction H5.

```bash
vc_job_id=YOUR_NEW_JOB_ID
vc_out="results/v01_xatlas_protocol_freeze/job_$vc_job_id"
sacct -X -j "$vc_job_id" --format=JobID,State,ExitCode,Elapsed
sha256sum --quiet -c "$vc_out/SHA256SUMS" && cat "$vc_out/summary.json"
```

Expect 1,088 tasks, 6,637 genes, 871 retained flags and
`protocol_tag_pending: true`. Review the protocol and risk-policy tables
before tagging.

## Confirmed preparation run

The user supplied Slurm and checksum output for job `3251266`.
It completed with `COMPLETED 0:0` in 18 seconds and passed its
`SHA256SUMS` check at
`results/v01_xatlas_protocol_freeze/job_3251266`.

The reported bundle contains 1,088 tasks, 6,637 genes and 871 retained
primary-policy tasks. Both cell contexts are confirmed and count samples
have passed. Full matrix validation and whole-H5AD MD5 verification are
still pending. The prediction H5 is pinned by SHA256
`d086518cba4e021cd4ca73b1f8edc1c8d4cdf0d59178e85581da2382aacdd8f4`.

The run reports `protocol_tag_pending: true`. Archive the actual files
with the command below and publish the tag to complete this freeze.
Keep the prepared summary unchanged after tagging so it records the
state of that run. External response construction and performance
scoring follow the published protocol tag.

## Archive the actual QC and bundle, then tag

The following command uses the confirmed Step 36 job ID and archives the pending
HEK293T crosswalk, shared feature axis, full cell audits, count audit and
protocol bundle. The prediction H5 remains at its hashed HPC path.

```bash
(
  set -euo pipefail
  cd "$HOME/VC_reliability_repo"
  git pull --ff-only origin dev
  vc_job_id=3251266
  vc_runs=(
    qc/v02_xatlas_gene_axis/job_3249583
    results/v01_xatlas_shared_gene_axis/job_3249654
    qc/v01_xatlas_cell_metadata/job_3249703
    qc/v01_xatlas_cell_metadata/job_3249748
    qc/v03_xatlas_count_layout/job_3251048
    "results/v01_xatlas_protocol_freeze/job_$vc_job_id"
  )
  vc_files=(configs/v01_xatlas_external_protocol.json)
  for vc_run in "${vc_runs[@]}"; do
    sha256sum --quiet -c "$vc_run/SHA256SUMS"
    vc_files+=("$vc_run"/*.json "$vc_run"/*.tsv "$vc_run/code_commit.txt" "$vc_run/SHA256SUMS")
  done
  vc_files+=(
    logs/v02_xatlas_gene_axis/step32_3249583.out
    logs/v01_xatlas_shared_gene_axis/step33_3249654.out
    logs/v01_xatlas_cell_metadata/step34_3249703.out
    logs/v01_xatlas_cell_metadata/step34_3249748.out
    logs/v03_xatlas_count_layout/step35b_3251048.out
    "logs/v01_xatlas_protocol_freeze/step36_$vc_job_id.out"
  )
  vc_manifest="manifests/v01_xatlas_external_protocol_$vc_job_id.sha256"
  sha256sum -- "${vc_files[@]}" > "$vc_manifest"
  sha256sum --quiet -c "$vc_manifest"
  git add -- "${vc_files[@]}" "$vc_manifest"
  git diff --cached --check -- "${vc_files[@]}" "$vc_manifest"
  if ! git diff --cached --quiet -- "${vc_files[@]}" "$vc_manifest"; then
    git commit --only -m "protocol: archive X-Atlas external evaluation bundle" -- \
      "${vc_files[@]}" "$vc_manifest"
  fi
  git tag -a xatlas-external-protocol-v01 -m "Freeze X-Atlas external protocol before response construction"
  git -c credential.helper= -c credential.username=mumuzishuo push origin dev xatlas-external-protocol-v01
)
```

The tag pins the protocol's archive commit. The prepared run summary
records the state before that tag was created. Retain that original
summary and use the published tag as the freeze marker.

Next, choose a local intake or sequential range strategy for constructing
the full responses. Check available HPC storage and any existing complete
H5AD copies before starting a large transfer. Apply the tagged response
and evaluation rules and record subsequent implementation commits.
