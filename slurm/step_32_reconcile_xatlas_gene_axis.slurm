#!/bin/bash -l
#SBATCH --job-name=vc_xatlas_map
#SBATCH --account=zhenwei01_bio214
#SBATCH --partition=cpu8358
#SBATCH --qos=26cores
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --output=logs/v02_xatlas_gene_axis/step32_%j.out
#SBATCH --error=logs/v02_xatlas_gene_axis/step32_%j.err

set -euo pipefail
cd "$HOME/VC_reliability_repo"
module load anaconda3/2022.10-gcc-8.5.0-4dp3trd
export PYTHONPATH="$PWD/.local_packages/pyarrow16${PYTHONPATH:+:$PYTHONPATH}"

vc_line=${1:-HCT116}
vc_out="qc/v02_xatlas_gene_axis/job_$SLURM_JOB_ID"
vc_run=results/v01_xatlas_prediction_candidate/job_3239864
vc_features="$vc_run/feature_axis.tsv"
vc_metadata=metadata/v01_external_catalog/gene_metadata.parquet
vc_params=qc/v01_xatlas_expression_feature_overlap/parameters.json
vc_script=scripts/external_metadata/12_reconcile_xatlas_gene_axis.py
vc_job=slurm/step_32_reconcile_xatlas_gene_axis.slurm
vc_catalog=manifests/v01_xatlas_figshare_article.sha256
vc_args=()
vc_anchor_inputs=()

echo "OUTPUT_DIR=$vc_out"
sha256sum --quiet -c "$vc_catalog" \
    manifests/v01_xatlas_prediction_candidate_3239864.sha256 \
    manifests/v01_xatlas_expression_feature_review.sha256 \
    manifests/v01_legacy_code.sha256

if [ "$vc_line" = HCT116 ]; then
    vc_anchor=qc/v01_xatlas_gene_axis/job_3240012
    sha256sum --quiet -c "$vc_anchor/SHA256SUMS"
    vc_args=(--anchor-dir "$vc_anchor")
    vc_anchor_inputs=("$vc_anchor"/{summary.json,feature_h5ad_mapping.tsv,SHA256SUMS})
fi

python3 -u "$vc_script" \
    --cell-line "$vc_line" \
    --features "$vc_features" \
    --gene-metadata "$vc_metadata" \
    --dictionary-parameters "$vc_params" \
    --output-dir "$vc_out" \
    "${vc_args[@]}"

git rev-parse HEAD > "$vc_out/code_commit.txt"
sha256sum -- "$vc_out"/{feature_h5ad_mapping.tsv,summary.json,code_commit.txt} \
    "$vc_script" "$vc_job" "$vc_features" "$vc_metadata" "$vc_params" "$vc_catalog" \
    scripts/external_metadata/{03_xatlas_expression_overlap,08_probe_xatlas_expression_index,11_probe_xatlas_gene_axis}.py \
    manifests/v01_legacy_code.sha256 "${vc_anchor_inputs[@]}" > "$vc_out/SHA256SUMS"
sha256sum --quiet -c "$vc_out/SHA256SUMS"
echo "XATLAS_AXIS_RECONCILIATION_COMPLETE $SLURM_JOB_ID"
