#!/bin/bash -l
#SBATCH --job-name=vc_xatlas_netprobe
#SBATCH --account=zhenwei01_bio214
#SBATCH --partition=cpu8358
#SBATCH --qos=26cores
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --output=logs/v01_xatlas_download_route_probe/step37d_%j.out
#SBATCH --error=logs/v01_xatlas_download_route_probe/step37d_%j.err

set -euo pipefail
cd "$HOME/VC_reliability_repo"
module load anaconda3/2022.10-gcc-8.5.0-4dp3trd

vc_script=scripts/external_metadata/20_probe_xatlas_download_routes.py
vc_job=slurm/step_37d_xatlas_download_route_probe.slurm
vc_out="qc/v01_xatlas_download_route_probe/job_$SLURM_JOB_ID"
vc_catalog=manifests/v01_xatlas_figshare_article.sha256
vc_commit=$(git rev-parse HEAD)
sha256sum --quiet -c "$vc_catalog"
mkdir -p qc/v01_xatlas_download_route_probe
python3 -u "$vc_script" "$vc_out"
printf '%s\n' "$vc_commit" > "$vc_out/code_commit.txt"
sha256sum -- "$vc_out/summary.json" "$vc_out/code_commit.txt" \
  "$vc_script" "$vc_job" "$vc_catalog" \
  metadata/v01_external_catalog/xatlas_figshare_article.json > "$vc_out/SHA256SUMS"
sha256sum --quiet -c "$vc_out/SHA256SUMS"
echo "XATLAS_DOWNLOAD_ROUTE_PROBE_COMPLETE $SLURM_JOB_ID"
