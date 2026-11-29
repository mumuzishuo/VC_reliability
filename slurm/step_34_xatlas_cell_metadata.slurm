#!/bin/bash -l
#SBATCH --job-name=vc_xatlas_obs
#SBATCH --account=zhenwei01_bio214
#SBATCH --partition=cpu8358
#SBATCH --qos=26cores
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/v01_xatlas_cell_metadata/step34_%j.out
#SBATCH --error=logs/v01_xatlas_cell_metadata/step34_%j.err

set -euo pipefail
cd "$HOME/VC_reliability_repo"
module load anaconda3/2022.10-gcc-8.5.0-4dp3trd

vc_line=${1:-HCT116}
case "$vc_line" in
  HCT116|HEK293T) ;;
  *) echo "Unknown X-Atlas cell line: $vc_line" >&2; exit 2 ;;
esac
vc_qc="qc/v01_xatlas_${vc_line,,}_observed"
vc_out="qc/v01_xatlas_cell_metadata/job_$SLURM_JOB_ID"
vc_candidate=results/v01_xatlas_prediction_candidate/job_3239864
vc_axis=results/v01_xatlas_shared_gene_axis/job_3249654
vc_script=scripts/external_metadata/14_audit_xatlas_cell_metadata.py
vc_job=slurm/step_34_xatlas_cell_metadata.slurm
vc_commit=$(git rev-parse HEAD)
echo "OUTPUT_DIR=$vc_out"

vc_inputs=(
    manifests/v01_xatlas_figshare_article.sha256
    manifests/v01_xatlas_prediction_candidate_3239864.sha256
    manifests/v01_xatlas_hct116_observed_inputs.sha256
    "$vc_qc/SHA256SUMS" "$vc_axis/SHA256SUMS"
)
if [ "$vc_line" = HEK293T ]; then
    vc_inputs+=(manifests/v01_xatlas_hek293t_guide_calls.sha256)
fi
sha256sum --quiet -c "${vc_inputs[@]}"

vc_local=()
if [ "$#" -ge 2 ]; then
    vc_local=(--h5ad "$2")
fi
python3 -u "$vc_script" --cell-line "$vc_line" \
    --candidate-tasks "$vc_candidate/task_eligibility.tsv" --output-dir "$vc_out" \
    "${vc_local[@]}"

printf '%s\n' "$vc_commit" > "$vc_out/code_commit.txt"
sha256sum -- "$vc_out"/{summary.json,gem_control_counts.tsv,task_support.tsv,code_commit.txt} \
    "${vc_inputs[@]}" "$vc_script" "$vc_job" \
    scripts/external_metadata/{02_xatlas_guide_overlap,05_xatlas_observed_support,08_probe_xatlas_expression_index,13_xatlas_obs_range}.py \
    > "$vc_out/SHA256SUMS"
sha256sum --quiet -c "$vc_out/SHA256SUMS"
echo "XATLAS_CELL_METADATA_AUDIT_COMPLETE $SLURM_JOB_ID"
