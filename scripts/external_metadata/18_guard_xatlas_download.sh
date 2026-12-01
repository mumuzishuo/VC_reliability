#!/usr/bin/env bash
# Serialize future retries without changing the running v01 downloader.
set -euo pipefail

cell_line="${1:-HCT116}"
report_dir="${2:?Usage: bash 18_guard_xatlas_download.sh CELL_LINE REPORT_DIR}"
data_dir="${VC_XATLAS_RAW:-$HOME/VC_reliability/raw/xatlas_v3}"
repo_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)

# These v01 jobs predate the directory lock. Wait for this context's job to end.
case "$cell_line" in
  HCT116) legacy_job=3252363 ;;
  HEK293T) legacy_job=3254594 ;;
  *) echo "Expected HCT116 or HEK293T" >&2; exit 1 ;;
esac
if ! active_jobs=$(squeue -h -u "$(id -un)" -o '%i'); then
  echo "Cannot read Slurm state; refusing to start another writer" >&2
  exit 75
fi
if grep -Fxq "$legacy_job" <<< "$active_jobs"; then
  echo "Legacy $cell_line job $legacy_job is still active; keep that job" >&2
  exit 75
fi

mkdir -p "$data_dir"
lock_dir="$data_dir/${cell_line}_filtered_dual_guide_cells.h5ad.writer-lock"
if ! mkdir -- "$lock_dir"; then
  echo "Writer directory exists: $lock_dir" >&2
  echo "Check its owner and Slurm state before clearing a stale directory" >&2
  exit 75
fi
owner="$lock_dir/owner_${SLURM_JOB_ID:-manual}_$$"

release_lock() {
  if [ -f "$owner" ]; then
    rm -- "$owner"
    rmdir -- "$lock_dir"
  fi
}
trap release_lock EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

printf 'JOB_ID=%s\nHOST=%s\nPID=%s\n' \
  "${SLURM_JOB_ID:-manual}" "$(hostname)" "$$" > "$owner"
date -u '+START_UTC=%Y-%m-%dT%H:%M:%SZ' >> "$owner"
echo "WRITER_DIRECTORY_ACQUIRED $cell_line"
bash "$repo_dir/scripts/external_metadata/17_download_xatlas_h5ad.sh" \
  "$cell_line" "$report_dir"
