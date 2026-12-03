"""Read part of a remote HDF5 file (for example an .h5ad) with HTTP range requests.

Purpose: read only the cell or sample metadata table (`obs`) of a large GEO
supplementary file without downloading the whole file or the expression matrix.
Every byte fetched is counted and a hard cap aborts the read, so it cannot
silently turn into a large download.

h5py accepts a Python file-like object, so this exposes one backed by range
requests with an aligned block cache.
"""
from __future__ import annotations

import io

import requests


class ByteCapExceeded(RuntimeError):
    pass


class RangeFile(io.RawIOBase):
    def __init__(self, url: str, cap_bytes: int = 40 * 1024 * 1024, block: int = 1024 * 1024, timeout: int = 120):
        self.url, self.cap, self.block, self.timeout = url, cap_bytes, block, timeout
        self.session = requests.Session()
        r = self.session.head(url, allow_redirects=True, timeout=timeout)
        r.raise_for_status()
        self.size = int(r.headers["Content-Length"])
        self.accept_ranges = r.headers.get("Accept-Ranges", "").lower() == "bytes"
        if not self.accept_ranges:
            raise RuntimeError("server does not advertise byte-range support; refusing to read (would download the whole file)")
        self.pos = 0
        self.cache: dict[int, bytes] = {}
        self.bytes_fetched = 0
        self.n_requests = 0

    # io protocol ---------------------------------------------------------
    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, offset: int, whence: int = 0) -> int:
        if whence == 0:
            self.pos = offset
        elif whence == 1:
            self.pos += offset
        else:
            self.pos = self.size + offset
        return self.pos

    def _block(self, idx: int) -> bytes:
        if idx not in self.cache:
            start = idx * self.block
            end = min(start + self.block, self.size) - 1
            if self.bytes_fetched + (end - start + 1) > self.cap:
                raise ByteCapExceeded(f"cap of {self.cap:,} bytes would be exceeded after {self.bytes_fetched:,}")
            r = self.session.get(self.url, headers={"Range": f"bytes={start}-{end}"}, timeout=self.timeout)
            if r.status_code != 206:
                raise RuntimeError(f"expected 206 Partial Content, got {r.status_code}; refusing to continue")
            self.cache[idx] = r.content
            self.bytes_fetched += len(r.content)
            self.n_requests += 1
        return self.cache[idx]

    def readinto(self, b) -> int:
        n = len(b)
        if self.pos >= self.size or n == 0:
            return 0
        n = min(n, self.size - self.pos)
        out = bytearray()
        p = self.pos
        while len(out) < n:
            idx, off = divmod(p, self.block)
            chunk = self._block(idx)[off:]
            take = min(len(chunk), n - len(out))
            out += chunk[:take]
            p += take
        b[:n] = out
        self.pos += n
        return n
