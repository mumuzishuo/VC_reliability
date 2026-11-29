"""Cache bounded Figshare ranges for reading X-Atlas H5AD metadata."""

from importlib import import_module
from urllib.parse import urlsplit

probe = import_module("08_probe_xatlas_expression_index")


class CachedRangeReader(probe.RangeReader):
    """Reuse byte blocks across the many small reads that HDF5 makes."""

    BLOCK_BYTES = 4 * 1024 * 1024
    MAX_BYTES = 1024 * 1024 * 1024
    MAX_REQUESTS = 256

    def __init__(self, url, size):
        super().__init__(url, size)
        self.blocks = {}

    def block(self, start):
        if start in self.blocks:
            return self.blocks[start]
        count = min(self.BLOCK_BYTES, self.size - start)
        if self.bytes_read + count > self.MAX_BYTES or self.requests >= self.MAX_REQUESTS:
            raise OSError("H5AD metadata read reached the range budget")

        self.requests += 1
        data, content_range, encoding, etag, url = probe.curl_range(self.url, start, count)
        expected = f"bytes {start}-{start + count - 1}/{self.size}"
        if (len(data) != count or content_range != expected
                or encoding not in ("", "identity") or urlsplit(url).scheme != "https"):
            raise OSError(f"Invalid Figshare range at byte {start}")
        if self.requests > 1 and etag != self.etag:
            raise OSError("Figshare ETag changed during the metadata read")

        self.etag = etag
        self.bytes_read += count
        self.blocks[start] = data
        return data

    def readinto(self, buffer):
        count = max(0, min(len(buffer), self.size - self.position))
        copied = 0
        while copied < count:
            start = self.position // self.BLOCK_BYTES * self.BLOCK_BYTES
            block = self.block(start)
            offset = self.position - start
            take = min(count - copied, len(block) - offset)
            buffer[copied:copied + take] = block[offset:offset + take]
            self.position += take
            copied += take
        return copied

    def close(self):
        self.blocks.clear()
        super().close()
