#!/usr/bin/env python3
"""Run the existing count checks with smaller ranges and visible progress."""

from importlib import import_module
import json
import time
from urllib.parse import urlsplit

audit = import_module("15_audit_xatlas_count_layout")
ranges = import_module("13_xatlas_obs_range")
original_read_row = audit.read_row


class CountRangeReader(ranges.CachedRangeReader):
    """Fetch a whole HDF5 request with at most 64 KiB padding at each end."""

    BLOCK_BYTES = 64 * 1024
    MAX_REQUESTS = 1024

    def readinto(self, buffer):
        start = self.position
        count = max(0, min(len(buffer), self.size - start))
        if count == 0:
            return 0

        cached = next(((offset, data) for offset, data in self.blocks.items()
                       if offset <= start and start + count <= offset + len(data)), None)
        if cached is None:
            offset = start // self.BLOCK_BYTES * self.BLOCK_BYTES
            stop = min(self.size, ((start + count - 1) // self.BLOCK_BYTES + 1) * self.BLOCK_BYTES)
            length = stop - offset
            if self.requests >= self.MAX_REQUESTS:
                raise OSError(f"Count request limit reached: {self.requests}/{self.MAX_REQUESTS}")
            if self.bytes_read + length > self.MAX_BYTES:
                raise OSError(f"Count byte limit reached: {self.bytes_read}+{length}/{self.MAX_BYTES}")
            self.requests += 1
            print(f"COUNT_RANGE {self.requests} start={offset} bytes={length}", flush=True)
            started = time.monotonic()
            data, actual_range, encoding, etag, url = ranges.probe.curl_range(self.url, offset, length)
            expected = f"bytes {offset}-{stop - 1}/{self.size}"
            if (len(data) != length or actual_range != expected
                    or encoding not in ("", "identity") or urlsplit(url).scheme != "https"):
                raise OSError(f"Invalid count range at byte {offset}")
            if self.requests > 1 and etag != self.etag:
                raise OSError("Figshare ETag changed during count inspection")
            self.etag = etag
            self.bytes_read += length
            self.blocks[offset] = data
            cached = offset, data
            print(f"COUNT_RANGE_DONE {self.requests} seconds={time.monotonic() - started:.1f}"
                  f" total_bytes={self.bytes_read}", flush=True)

        offset, data = cached
        buffer[:count] = data[start - offset:start - offset + count]
        self.position += count
        return count


def read_row_with_progress(matrix, layout, row, n_columns):
    if row == 0:
        print("COUNT_SCHEMA " + json.dumps(audit.matrix_schema(matrix)), flush=True)
    print(f"COUNT_ROW_START row_0based={row}", flush=True)
    result = original_read_row(matrix, layout, row, n_columns)
    print(f"COUNT_ROW_READ row_0based={row} entries={len(result[1])}", flush=True)
    return result


def main():
    # Reuse the archived checker and its row selection. Configure I/O only in
    # this entry point so earlier runs retain their recorded script checksums.
    audit.cells.ranges.CachedRangeReader = CountRangeReader
    audit.read_row = read_row_with_progress
    print("COUNT_RANGE_PADDING_BYTES=65536", flush=True)
    print(f"COUNT_MAX_REQUESTS_PER_FILE={CountRangeReader.MAX_REQUESTS}", flush=True)
    print(f"COUNT_MAX_BYTES_PER_FILE={CountRangeReader.MAX_BYTES}", flush=True)
    audit.main()


if __name__ == "__main__":
    main()
