#!/bin/bash -l
#SBATCH --job-name=vc_xatlas_guarded
#SBATCH --account=zhenwei01_bio214
#SBATCH --partition=cpu8358
#SBATCH --qos=26cores
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=48:00:00
#SBATCH --output=logs/v02_xatlas_h5ad_intake/step37b_%j.out
#SBATCH --error=logs/v02_xatlas_h5ad_intake/step37b_%j.err

set -euo pipefail
cd "$HOME/VC_reliability_repo"
module load anaconda3/2022.10-gcc-8.5.0-4dp3trd

vc_cell_line="${1:-HCT116}"
vc_script=scripts/external_metadata/18_guard_xatlas_download.sh
vc_job=slurm/step_37b_guard_xatlas_download.slurm
vc_out="qc/v02_xatlas_h5ad_intake/job_$SLURM_JOB_ID"
mkdir -p qc/v02_xatlas_h5ad_intake
mkdir "$vc_out"
git rev-parse HEAD > "$vc_out/code_commit.txt"
git rev-parse 'xatlas-external-protocol-v01^{commit}' > "$vc_out/protocol_commit.txt"
test "$(cat "$vc_out/protocol_commit.txt")" = 318a5e2162151a7245bf9df983830dfb3f465553

vc_catalog=manifests/v01_xatlas_figshare_article.sha256
sha256sum --quiet -c "$vc_catalog"
bash -n "$vc_script"
bash "$vc_script" "$vc_cell_line" "$vc_out"

sha256sum -- "$vc_out"/{source.tsv,raw_file.sha256,code_commit.txt,protocol_commit.txt} \
  "$vc_script" "$vc_job" scripts/external_metadata/17_download_xatlas_h5ad.sh "$vc_catalog" \
  metadata/v01_external_catalog/xatlas_figshare_article.json > "$vc_out/SHA256SUMS"
sha256sum --quiet -c "$vc_out/SHA256SUMS"
echo "XATLAS_GUARDED_INTAKE_COMPLETE $SLURM_JOB_ID"
