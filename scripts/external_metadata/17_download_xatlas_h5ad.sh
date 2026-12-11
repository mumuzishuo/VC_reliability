#!/usr/bin/env bash
# Download one pinned Figshare v3 H5AD and verify the complete file.
set -euo pipefail

cell_line="${1:-HCT116}"
report_dir="${2:?Usage: bash 17_download_xatlas_h5ad.sh CELL_LINE REPORT_DIR}"
data_dir="${VC_XATLAS_RAW:-$HOME/VC_reliability/raw/xatlas_v3}"

case "$cell_line" in
  HCT116)
    file_id=55021257
    expected_bytes=209354246272
    expected_md5=223d9171f2826cff7d6c251dc44f6097
    ;;
  HEK293T)
    file_id=55074802
    expected_bytes=350164035901
    expected_md5=800f112016036d393b4f23a64a0ec58c
    ;;
  *) echo "Expected HCT116 or HEK293T" >&2; exit 1 ;;
esac

mkdir -p "$data_dir" "$report_dir"
file="$data_dir/${cell_line}_filtered_dual_guide_cells.h5ad"
partial="$file.partial"
url="https://api.figshare.com/v2/file/download/$file_id"

# Prevent two jobs from writing the same file.
exec 9>"$file.lock"
if ! flock -n 9; then
  echo "Another download or verification job holds $file.lock" >&2
  exit 1
fi

date -u '+START_UTC=%Y-%m-%dT%H:%M:%SZ'
printf 'CELL_LINE=%s\nURL=%s\nFILE=%s\nEXPECTED_BYTES=%s\n' \
  "$cell_line" "$url" "$file" "$expected_bytes"

candidate="$file"
if [ ! -e "$file" ]; then
  candidate="$partial"
  current_bytes=0
  if [ -e "$partial" ]; then
    test -f "$partial"
    current_bytes=$(stat -c '%s' -- "$partial")
  fi
  printf 'RESUME_BYTES=%s\n' "$current_bytes"
  if [ "$current_bytes" -gt "$expected_bytes" ]; then
    echo "Partial file exceeds the expected size; inspect it before retrying" >&2
    exit 1
  fi

  # This checks filesystem space. Individual quota remains a user prerequisite.
  available_bytes=$(df -PB1 "$data_dir" | awk 'NR == 2 {print $4}')
  required_bytes=$((expected_bytes - current_bytes + 10737418240))
  if [ "$available_bytes" -lt "$required_bytes" ]; then
    echo "Need remaining file bytes plus 10 GiB free space" >&2
    exit 1
  fi

  if [ "$current_bytes" -lt "$expected_bytes" ]; then
    echo "Starting or resuming download. Curl progress is in the Slurm .err log."
    max_attempts=12
    retry_delay=300
    for ((attempt=1; attempt<=max_attempts; attempt++)); do
      printf 'DOWNLOAD_ATTEMPT=%s/%s\n' "$attempt" "$max_attempts"
      # Slurm bounds the whole job; do not cut a healthy slow transfer at 36 hours.
      # Each attempt starts at the official URL and resumes the local prefix.
      if curl --disable --fail --show-error --location --progress-bar \
          --proto '=https' --proto-redir '=https' --max-redirs 4 \
          --connect-timeout 30 --max-time 0 \
          --speed-limit 32768 --speed-time 300 \
          --header 'Accept-Encoding: identity' \
          --continue-at - --max-filesize "$expected_bytes" \
          --output "$partial" \
          --write-out 'HTTP=%{http_code} CURL_EXIT=%{exitcode} BYTES_THIS_ATTEMPT=%{size_download} SECONDS=%{time_total} AVG_BYTES_PER_SECOND=%{speed_download}\n' \
          -- "$url"; then
        break
      fi
      if [ "$attempt" -eq "$max_attempts" ]; then
        echo "Download failed; partial file is preserved for a new job" >&2
        exit 1
      fi
      echo "Retrying after $retry_delay seconds; partial file is preserved."
      sleep "$retry_delay"
    done
  fi
fi

test -f "$candidate"
actual_bytes=$(stat -c '%s' -- "$candidate")
if [ "$actual_bytes" -ne "$expected_bytes" ]; then
  echo "Size mismatch: found $actual_bytes; expected $expected_bytes" >&2
  exit 1
fi

echo "Checking full-file MD5. This reads the entire H5AD."
printf '%s  %s\n' "$expected_md5" "$candidate" | md5sum -c -

# Publish without replacing an existing final file.
if [ "$candidate" = "$partial" ]; then
  ln -- "$partial" "$file"
  rm -- "$partial"
fi

echo "Computing SHA256. This is a second full-file read."
sha256sum -- "$file" > "$report_dir/raw_file.sha256"
printf 'cell_line\tfigshare_file_id\tdoi\tsize_bytes\tverified_md5\tlocal_path\n' \
  > "$report_dir/source.tsv"
printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
  "$cell_line" "$file_id" '10.25452/figshare.plus.29190726.v3' \
  "$actual_bytes" "$expected_md5" "$file" >> "$report_dir/source.tsv"

echo "XATLAS_H5AD_SIZE_MD5_SHA256_OK $cell_line"
