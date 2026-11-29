#!/bin/bash -l
#SBATCH --job-name=vc_xatlas_shared_axis
#SBATCH --account=zhenwei01_bio214
#SBATCH --partition=cpu8358
#SBATCH --qos=26cores
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=logs/v01_xatlas_shared_gene_axis/step33_%j.out
#SBATCH --error=logs/v01_xatlas_shared_gene_axis/step33_%j.err

set -euo pipefail
cd "$HOME/VC_reliability_repo"
module load anaconda3/2022.10-gcc-8.5.0-4dp3trd
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

vc_candidate=results/v01_xatlas_prediction_candidate/job_3239864
vc_hct=qc/v02_xatlas_gene_axis/job_3249568
vc_hek=qc/v02_xatlas_gene_axis/job_3249583
vc_out="results/v01_xatlas_shared_gene_axis/job_$SLURM_JOB_ID"
vc_script=scripts/development/03_align_xatlas_predictions.py
vc_job=slurm/step_33_xatlas_shared_gene_axis.slurm
vc_code_commit=$(git rev-parse HEAD)
echo "OUTPUT_DIR=$vc_out"

vc_inputs=(
    manifests/v01_legacy_code.sha256
    manifests/v01_xatlas_prediction_candidate_3239864.sha256
    manifests/v02_xatlas_gene_axis_3249568.sha256
    "$vc_candidate/SHA256SUMS" "$vc_hct/SHA256SUMS" "$vc_hek/SHA256SUMS"
)
sha256sum --quiet -c "${vc_inputs[@]}"

python3 -u "$vc_script" --candidate-dir "$vc_candidate" \
    --hct116 "$vc_hct" --hek293t "$vc_hek" --output-dir "$vc_out"

printf '%s\n' "$vc_code_commit" > "$vc_out/code_commit.txt"
sha256sum -- "$vc_out"/{feature_axis.tsv,excluded_features.tsv,predictions.h5,summary.json,code_commit.txt} \
    "${vc_inputs[@]}" "$vc_script" "$vc_job" > "$vc_out/SHA256SUMS"
sha256sum --quiet -c "$vc_out/SHA256SUMS"
echo "XATLAS_SHARED_GENE_AXIS_COMPLETE $SLURM_JOB_ID"
