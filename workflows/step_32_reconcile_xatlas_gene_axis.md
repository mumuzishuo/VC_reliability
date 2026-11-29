# Step 32 · Reconcile the X-Atlas gene axis

Step 31 found 13 literal candidate Ensembl matches in the HCT116 `_index`.
Use the author's already downloaded `gene_metadata.parquet`, pinned by
the Step 22 SHA256 and size, to examine exact names in this release.
The [dataset card](https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion/blob/main/README.md)
documents its `ensembl_id`, `gene_name`, and `gene_token_id` fields.
Use the original [Figshare v3 H5AD](https://doi.org/10.25452/figshare.plus.29190726.v3).

## Mapping rules

1. Verify the Step 30 candidate identifiers and tokens against the
   pinned dictionary. Read the H5AD `var` index via the existing bounded
   range reader. Use the dictionary's literal Ensembl identifiers for
   Ensembl-shaped labels. Use exact release `gene_name` for other labels.
2. Check name ambiguity in the **full dictionary**. A candidate may map
   only when it gets one unambiguous matrix column. Keep missing labels,
   duplicate columns and ambiguous names in the report. Preserve labels
   with their original case and spelling. Versioned IDs are not stripped.
3. Verify all 13 direct HCT116 matches from Step 31 at their original
   columns. Compute full-index correspondence diagnostics as well as
   candidate correspondence. Compare token numbers with column numbers
   for diagnosis only. Determine column numbers from the actual index.

This audit decodes the feature dictionary and H5AD `var` index. Keep the
current predictor coefficients, risk ordering, and candidate axes as fixed
inputs. Review any unresolved IDs before changing the panel. The frozen
evaluation requires separate full cell metadata reconciliation.

## Archive Step 31 and submit the HCT116 crosswalk

The run uses the existing `.local_packages/pyarrow16` and the Parquet
verified in Steps 20–22. It runs with 1 CPU and 2 GB in `cpu8358` under
`zhenwei01_bio214` and `26cores`. Expect several minutes of range I/O with
a 30 minute time limit. Each new output path includes the job ID.

```bash
(
  set -euo pipefail
  cd "$HOME/VC_reliability_repo"
  git pull --ff-only origin dev

  vc_out=qc/v01_xatlas_gene_axis/job_3240012
  vc_manifest=manifests/v01_xatlas_gene_axis_3240012.sha256
  vc_files=("$vc_out"/{feature_h5ad_mapping.tsv,summary.json,code_commit.txt,SHA256SUMS}
            logs/v01_xatlas_gene_axis/step31_3240012.out)

  sha256sum --quiet -c "$vc_out/SHA256SUMS"
  sha256sum -- "${vc_files[@]}" > "$vc_manifest"
  git add -- "${vc_files[@]}" "$vc_manifest"
  git diff --cached --check -- "${vc_files[@]}" "$vc_manifest"
  git commit --only -m "results: archive HCT116 literal gene-axis audit" -- \
    "${vc_files[@]}" "$vc_manifest"
  git -c credential.helper= -c credential.username=mumuzishuo push origin dev

  mkdir -p logs/v02_xatlas_gene_axis
  sbatch slurm/step_32_reconcile_xatlas_gene_axis.slurm
)
```

## Verify the new job

```bash
vc_job_id=YOUR_JOB_ID
vc_out="qc/v02_xatlas_gene_axis/job_$vc_job_id"
sacct -X -j "$vc_job_id" --format=JobID,State,ExitCode,Elapsed
sha256sum --quiet -c "$vc_out/SHA256SUMS" && cat "$vc_out/summary.json"
```

Inspect `n_mapped`, `n_unresolved`, `n_step31_direct_anchors_verified`,
`candidate_mapping_methods`, and `full_index_dictionary_bijection`.
Keep the mapping TSV, summary, input and output SHA256, commit ID and log.
Use the same dictionary and independent H5AD index check for HEK293T
after the HCT116 result is reviewed.
