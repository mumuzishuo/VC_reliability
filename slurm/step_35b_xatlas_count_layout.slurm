#!/bin/bash -l
#SBATCH --job-name=vc_xatlas_counts3
#SBATCH --account=zhenwei01_bio214
#SBATCH --partition=cpu8358
#SBATCH --qos=26cores
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/v03_xatlas_count_layout/step35b_%j.out
#SBATCH --error=logs/v03_xatlas_count_layout/step35b_%j.err

set -euo pipefail
cd "$HOME/VC_reliability_repo"
module load anaconda3/2022.10-gcc-8.5.0-4dp3trd

vc_script=scripts/external_metadata/16_retry_xatlas_count_layout.py
vc_job=slurm/step_35b_xatlas_count_layout.slurm
vc_axis=results/v01_xatlas_shared_gene_axis/job_3249654
vc_hct=qc/v01_xatlas_cell_metadata/job_3249703
vc_hek=qc/v01_xatlas_cell_metadata/job_3249748
vc_out="qc/v03_xatlas_count_layout/job_$SLURM_JOB_ID"
vc_commit=$(git rev-parse HEAD)
echo "OUTPUT_DIR=$vc_out"

vc_inputs=(
    manifests/v01_xatlas_figshare_article.sha256
    "$vc_axis/SHA256SUMS" "$vc_hct/SHA256SUMS" "$vc_hek/SHA256SUMS"
)
sha256sum --quiet -c "${vc_inputs[@]}"

python3 -u "$vc_script" --feature-axis "$vc_axis/feature_axis.tsv" \
    --hct116-qc "$vc_hct" --hek293t-qc "$vc_hek" --output-dir "$vc_out"

printf '%s\n' "$vc_commit" > "$vc_out/code_commit.txt"
sha256sum -- "$vc_out"/{summary.json,sampled_row_checks.tsv,code_commit.txt} \
    "${vc_inputs[@]}" "$vc_axis/feature_axis.tsv" "$vc_hct/summary.json" "$vc_hek/summary.json" \
    "$vc_script" "$vc_job" scripts/external_metadata/15_audit_xatlas_count_layout.py \
    scripts/external_metadata/{02_xatlas_guide_overlap,05_xatlas_observed_support,08_probe_xatlas_expression_index,13_xatlas_obs_range,14_audit_xatlas_cell_metadata}.py \
    > "$vc_out/SHA256SUMS"
sha256sum --quiet -c "$vc_out/SHA256SUMS"
echo "XATLAS_COUNT_LAYOUT_AUDIT_COMPLETE $SLURM_JOB_ID"
