#!/bin/bash -l
#SBATCH --job-name=vc_xatlas_freeze
#SBATCH --account=zhenwei01_bio214
#SBATCH --partition=cpu8358
#SBATCH --qos=26cores
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=logs/v01_xatlas_protocol_freeze/step36_%j.out
#SBATCH --error=logs/v01_xatlas_protocol_freeze/step36_%j.err

set -euo pipefail
cd "$HOME/VC_reliability_repo"
module load anaconda3/2022.10-gcc-8.5.0-4dp3trd

vc_script=scripts/development/04_freeze_xatlas_protocol.py
vc_job=slurm/step_36_freeze_xatlas_protocol.slurm
vc_out="results/v01_xatlas_protocol_freeze/job_$SLURM_JOB_ID"
vc_commit=$(git rev-parse HEAD)
vc_inputs=(
    manifests/v01_legacy_code.sha256
    results/v01_xatlas_prediction_candidate/job_3239864/SHA256SUMS
    results/v01_xatlas_shared_gene_axis/job_3249654/SHA256SUMS
    qc/v01_xatlas_cell_metadata/job_3249703/SHA256SUMS
    qc/v01_xatlas_cell_metadata/job_3249748/SHA256SUMS
    qc/v03_xatlas_count_layout/job_3251048/SHA256SUMS
)
echo "OUTPUT_DIR=$vc_out"
sha256sum --quiet -c "${vc_inputs[@]}"
python3 -u "$vc_script" --output-dir "$vc_out"
printf '%s\n' "$vc_commit" > "$vc_out/code_commit.txt"
sha256sum -- "$vc_out"/{protocol.json,task_axis.tsv,risk_policy.tsv,feature_axis.tsv,excluded_features.tsv,summary.json,code_commit.txt} \
    "${vc_inputs[@]}" "$vc_script" "$vc_job" configs/v01_xatlas_external_protocol.json \
    scripts/development/02_prepare_xatlas_external.py > "$vc_out/SHA256SUMS"
sha256sum --quiet -c "$vc_out/SHA256SUMS"
echo "XATLAS_PROTOCOL_BUNDLE_PREPARED $SLURM_JOB_ID"
