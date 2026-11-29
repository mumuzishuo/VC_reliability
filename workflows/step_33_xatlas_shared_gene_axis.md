# Step 33 · Confirm the shared X-Atlas gene axis

Step 32 verified 6,637 of the 6,638 candidate expression genes in each
cell line (HCT116 job `3249568`, HEK293T job `3249583`). Both runs
reported `MKKS` (`ENSG00000125863`) as their sole ambiguous candidate.
The expected intersection therefore has 6,637 genes.

Check the complete mapping tables against the Step 30 candidate gene IDs
and tokens in order. Require a unique, in-range H5AD column for each mapped
gene in each cell line. Keep genes mapped in both and save the actual
column offsets for each H5AD. Save both statuses for every exclusion.

Slice the two archived Step 30 predictions on the shared feature
axis. Preserve task order, calibration coefficients, risk scores, tie
keys and the 871 retained-task flags. The anticipated prediction shape
is 1,088 tasks by 6,637 expression genes.

The job uses only the archived prediction H5 and the audited tables.
Full cell barcode, guide, sample and matched-control reconciliation
remains pending before the evaluation protocol and task panel are frozen.

## Submit on HPC

```bash
cd "$HOME/VC_reliability_repo" &&
git pull --ff-only origin dev &&
mkdir -p logs/v01_xatlas_shared_gene_axis &&
sbatch slurm/step_33_xatlas_shared_gene_axis.slurm
```

The job uses one CPU and 2 GB under `cpu8358` and `26cores` with a
ten-minute limit. The checksum lists from Steps 30 and 32 record the
required local inputs. The HEK293T results can be archived independently.

```bash
vc_job_id=YOUR_JOB_ID
vc_out="results/v01_xatlas_shared_gene_axis/job_$vc_job_id"
sacct -X -j "$vc_job_id" --format=JobID,State,ExitCode,Elapsed
sha256sum --quiet -c "$vc_out/SHA256SUMS" &&
  cat "$vc_out/summary.json" "$vc_out/excluded_features.tsv"
```

Look for 6,637 genes, 1,088 tasks, 871 retained flags and one `MKKS`
exclusion. `feature_axis.tsv` records the positions for each file.
`atlas_axis_confirmed` marks the shared feature check. The summary records
`cell_cohort_confirmed: false` until the full external cell audit.

Keep `predictions.h5` on the HPC. The output `SHA256SUMS` links the new
feature table, exclusions, predictions, summary and code commit to the
input manifests. The Step 30 task eligibility table remains the candidate
task reference.

## Archive the HEK293T mapping on GitHub

```bash
(
  set -euo pipefail
  cd "$HOME/VC_reliability_repo"
  git pull --ff-only origin dev

  vc_hek=qc/v02_xatlas_gene_axis/job_3249583
  vc_manifest=manifests/v02_xatlas_gene_axis_3249583.sha256
  vc_files=("$vc_hek"/{feature_h5ad_mapping.tsv,summary.json,code_commit.txt,SHA256SUMS}
            logs/v02_xatlas_gene_axis/step32_3249583.out)
  sha256sum --quiet -c "$vc_hek/SHA256SUMS"
  sha256sum -- "${vc_files[@]}" > "$vc_manifest"
  sha256sum --quiet -c "$vc_manifest"
  git add -- "${vc_files[@]}" "$vc_manifest"
  git diff --cached --check -- "${vc_files[@]}" "$vc_manifest"
  git commit --only -m "results: archive HEK293T gene-axis crosswalk" -- \
    "${vc_files[@]}" "$vc_manifest"
  git -c credential.helper= -c credential.username=mumuzishuo push origin dev
)
```
