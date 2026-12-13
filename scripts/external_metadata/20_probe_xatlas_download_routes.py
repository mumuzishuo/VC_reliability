#!/usr/bin/env python3
"""Compare bounded download requests without writing to any existing H5AD."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import socket
import subprocess
from tempfile import TemporaryDirectory
import time
from urllib.parse import urlsplit
import uuid
import xml.etree.ElementTree as ET

SAMPLE_BYTES = 1024 * 1024
REQUEST_SECONDS = 45
MARKER = "VC_PROBE_META:"
FILES = {"HCT116": (55021257, 209354246272),
         "HEK293T": (55074802, 350164035901)}
CONTROL_URL = ("https://huggingface.co/datasets/Xaira-Therapeutics/"
               "X-Atlas-Orion/resolve/main/metadata/gene_metadata.parquet")
CONTROL_SHA256 = "33900a0dbaeafb84601c7c8ba7c6642c440774fc3f49613dab11cf1f2bf0fdbf"


def header_hops(text):
    hops = []
    allowed = {"date", "age", "cache-control", "content-range", "etag",
               "retry-after", "server", "via", "x-cache"}
    for line in text.splitlines():
        if line.startswith("HTTP/"):
            hops.append({"http": line.split()[1]})
        elif hops and ":" in line:
            key, value = line.split(":", 1)
            key, value = key.lower(), value.strip()
            if key in allowed:
                hops[-1][key] = value
            elif key == "location":
                hops[-1]["redirect_host"] = urlsplit(value).hostname
                hops[-1]["redirect_sha256"] = hashlib.sha256(value.encode()).hexdigest()
    return hops


def probe(url, start, count, total, fresh=False, whole=False):
    """Keep at most count+1 body bytes, including when a server ignores Range."""
    began = time.monotonic()
    with TemporaryDirectory(prefix="vc-route-probe-") as folder:
        headers, metadata = Path(folder) / "headers", Path(folder) / "metadata"
        command = ["curl", "--disable", "--silent", "--show-error", "--location",
                   "--fail-with-body", "--proto", "=https", "--proto-redir", "=https",
                   "--max-redirs", "4", "--connect-timeout", "8",
                   "--max-time", str(REQUEST_SECONDS), "--max-filesize", str(count),
                   "--header", "Accept-Encoding: identity", "--dump-header", str(headers),
                   "--output", "-", "--write-out", "%{stderr}\n" + MARKER + "%{json}\n"]
        if not whole:
            command += ["--range", "{}-{}".format(start, start + count - 1)]
        if fresh:
            command += ["--header", "Cache-Control: no-cache"]
        command += ["--", url]
        with metadata.open("wb") as errors:
            process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=errors)
            try:
                body = process.stdout.read(count + 1)
                exceeded = len(body) > count
                if exceeded:
                    process.kill()
                exit_code = process.wait(timeout=REQUEST_SECONDS + 5)
            finally:
                process.stdout.close()
                if process.poll() is None:
                    process.kill()
                    process.wait()
        hops = header_hops(headers.read_text(errors="replace") if headers.exists() else "")
        fields = {}
        for line in metadata.read_text(errors="replace").splitlines():
            if line.startswith(MARKER):
                fields = json.loads(line[len(MARKER):])

    http = str(fields.get("http_code", hops[-1]["http"] if hops else "000")).zfill(3)
    seconds = float(fields.get("time_total", time.monotonic() - began))
    speed = float(fields.get("speed_download", len(body) / max(seconds, 0.001)))
    actual_range = hops[-1].get("content-range", "") if hops else ""
    expected_range = "bytes {}-{}/{}".format(start, start + count - 1, total)
    range_ok = http == "206" and actual_range == expected_range
    response_ok = range_ok or (whole and http == "200" and count == total)
    result = {"http": http, "curl_exit": exit_code, "body_bytes": len(body),
              "seconds": round(seconds, 3), "KiB_per_second": round(speed / 1024, 2),
              "final_host": urlsplit(fields.get("url_effective", "")).hostname,
              "content_range": actual_range, "range_valid": range_ok,
              "body_limit_exceeded": exceeded,
              "sample_complete": exit_code == 0 and response_ok and len(body) == count,
              "header_hops": hops}
    if response_ok and len(body) >= min(count, 16384) and not exceeded:
        result["prefix_sha256"] = hashlib.sha256(body[:min(count, 16384)]).hexdigest()
    if whole and result["sample_complete"]:
        result["control_sha256_matches_pin"] = hashlib.sha256(body).hexdigest() == CONTROL_SHA256
    if http.startswith(("4", "5")) and body:
        try:
            xml = ET.fromstring(body[:16384])
            for element in xml.iter():
                name = element.tag.rsplit("}", 1)[-1]
                if name in ("Code", "Message") and element.text:
                    message = re.sub(r"https?://\S+", "[url]", element.text.strip())
                    result["error_" + name.lower()] = message[:200]
        except ET.ParseError:
            result["error_body_format"] = "not_xml"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    version = subprocess.check_output(["curl", "--version"], universal_newlines=True).splitlines()[0]
    if tuple(map(int, version.split()[1].split(".")[:3])) < (7, 84, 0):
        raise RuntimeError("Load the Anaconda curl 7.84.0 environment")
    args.output_dir.mkdir(parents=True, exist_ok=False)
    root = Path(os.environ.get("VC_XATLAS_RAW", str(Path.home() / "VC_reliability/raw/xatlas_v3")))
    report = {"status": "DOWNLOAD_ROUTE_PROBE_ONLY", "hostname": socket.gethostname(),
              "curl_version": version, "sample_bytes": SAMPLE_BYTES,
              "request_seconds": REQUEST_SECONDS, "probes": []}
    try:
        report["previous_jobs"] = subprocess.check_output(
            ["sacct", "-X", "-j", "3324136,3324137",
             "--format=JobID,State,ExitCode,Elapsed,NodeList"],
            universal_newlines=True, stderr=subprocess.STDOUT, timeout=15)
    except (OSError, subprocess.SubprocessError):
        report["previous_jobs"] = "accounting unavailable"
    print("HOST=" + report["hostname"], flush=True)
    print(report["previous_jobs"], flush=True)
    requests = []
    for cell, (file_id, total) in FILES.items():
        final = root / (cell + "_filtered_dual_guide_cells.h5ad")
        local = final if final.exists() else Path(str(final) + ".partial")
        size = local.stat().st_size if local.exists() else 0
        if size > total:
            raise ValueError("Local file exceeds expected size: " + cell)
        offset = min(size, total - SAMPLE_BYTES)
        api = "https://api.figshare.com/v2/file/download/" + str(file_id)
        direct = "https://ndownloader.figshare.com/files/" + str(file_id)
        nonce = "?vc_probe=" + uuid.uuid4().hex
        for route, url, fresh in (("api", api, False), ("api_fresh", api + nonce, True),
                                  ("direct_fresh", direct + nonce, True)):
            requests.append((cell, route, url, offset, SAMPLE_BYTES, total, fresh, False, size))
    requests.append(("metadata_control", "huggingface", CONTROL_URL, 0, 881915,
                     881915, False, True, None))
    for cell, route, url, offset, count, total, fresh, whole, local_size in requests:
        print("PROBE_BEGIN " + cell + " " + route, flush=True)
        result = probe(url, offset, count, total, fresh=fresh, whole=whole)
        result.update(cell_line=cell, route=route, local_bytes=local_size,
                      source_url=url, range_start=offset, expected_size=total)
        report["probes"].append(result)
        preview = {key: value for key, value in result.items()
                   if key not in ("header_hops", "source_url", "prefix_sha256")}
        print("PROBE_RESULT " + json.dumps(preview, sort_keys=True), flush=True)
    (args.output_dir / "summary.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
