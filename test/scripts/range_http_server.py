#!/usr/bin/env python3
"""Serve a directory over HTTP, with byte ranges, for the HTTP reader tests.

`python3 -m http.server` ignores Range headers and answers every GET with the
whole file. httpfs then falls back to downloading the full file and logs a
WARNING, which DuckDB 2.0's shell prints with the query result, so the BAM
checks in test/shell/read_https.sh fail; and the range-request path that real
servers (S3, ENA, NCBI) put httpfs on is never exercised. This server answers
`Range: bytes=FIRST-LAST`, the one form httpfs sends, with 206 Partial
Content as those servers do. Anything else is served as http.server serves it.

Path prefixes make a download of a file fail as downloads do. A download is a GET of the
whole file, without a Range header, as miint's readers download; the prefixes leave
HEADs and range GETs, which httpfs sends to read part of a file such as its header,
served as usual, and count only downloads:
- /cut/N/<path>: the first N downloads of <path> send three quarters of the body, then
  reset the connection, as a dropped download does.
- /fail/K/<path>: the K-th download of <path> answers HTTP 500 with an HTML page; the
  others get the file.
- /empty/K/<path>: the K-th download of <path> answers HTTP 200 with an empty body.
- /slow/<path>: a download sends the first 600 bytes of the body, then a byte every
  100 ms.
Unlike those, /status/CODE/<path> answers every request for <path>, HEADs and range
GETs included, with HTTP CODE (4xx or 5xx) and a short HTML page, as a server that is
down (503) or refuses the object (403) does from the first request on.
/getstatus/CODE/<path> serves HEADs as usual and answers every GET with CODE, as a
server that fails once the file is open and its reads begin. Neither is counted.
Either goes before any other prefix, which then applies to the requests it lets through
(/getstatus/503/track/t/50/<path> serves HEADs of <path>); after one it reads as part of
the file's path.
The downloads are counted for as long as the server runs, so a test that counts them
needs a server of its own run, as run_tests.sh starts one.

Two paths measure how a client fetches by range, as remote readers that fetch in parallel do:
- /track/<tag>/<ms>/<path>: each range GET of <path> is held <ms> ms before it is answered, as
  a distant server's latency holds it, and counted under <tag> while it is in flight. HEADs and
  downloads are served as usual.
- /stats/<tag>: a CSV of the range GETs under <tag>: the most in flight at once
  (max_in_flight) and how many there were (range_gets). Use a tag no other test uses, and read
  its stats once the reads are done.

Usage: range_http_server.py PORT DIRECTORY   (listens on 127.0.0.1 only)
"""

import collections
import functools
import http.server
import io
import os
import re
import socket
import struct
import sys
import threading
import time
from http import HTTPStatus

RANGE = re.compile(r"bytes=(\d+)-(\d+)")
CUT = re.compile(r"/cut/(\d+)(/.*)")
FAIL = re.compile(r"/fail/(\d+)(/.*)")
FAULT = re.compile(r"/(?:(?:cut|fail|empty)/\d+|slow|track/[\w-]+/\d+)(/.*)")
TRACK = re.compile(r"/track/([\w-]+)/(\d+)(/.*)")
STATS = re.compile(r"/stats/([\w-]+)")
EMPTY = re.compile(r"/empty/(\d+)(/.*)")
STATUS = re.compile(r"/(status|getstatus)/([45]\d\d)(/.*)")
FAIL_PAGE = b"<!DOCTYPE HTML>\n<html><body>Internal Server Error</body></html>\n"
SLOW = "/slow"
SLOW_FIRST_BYTES = 600
SLOW_INTERVAL_SECONDS = 0.1

_gets = collections.Counter()
_gets_lock = threading.Lock()

# Per tag: [range GETs in flight now, the most in flight at once, range GETs in all].
_tracked = collections.defaultdict(lambda: [0, 0, 0])
_tracked_lock = threading.Lock()


def _count_get(path):
    with _gets_lock:
        _gets[path] += 1
        return _gets[path]


class RangeRequestHandler(http.server.SimpleHTTPRequestHandler):
    _was_reset = False

    def _drop_fault_prefix(self):
        fault = FAULT.fullmatch(self.path)
        if fault:
            self.path = fault[1]

    def _send_status(self):
        """Answers a /status/CODE/ path, or a GET of a /getstatus/CODE/ path, with that status;
        False for any other request, with a /getstatus/CODE/ prefix dropped."""
        status = STATUS.fullmatch(self.path)
        if not status:
            return False
        if status[1] == "getstatus" and self.command == "HEAD":
            self.path = status[3]
            return False
        page = f"<!DOCTYPE HTML>\n<html><body>HTTP {status[2]}</body></html>\n".encode()
        self.send_response(int(status[2]))
        self.send_header("Content-Type", "text/html")
        self.send_header("Content-Length", str(len(page)))
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(page)
        return True

    def do_HEAD(self):
        stats = STATS.fullmatch(self.path)
        if stats:
            self._send_stats(stats[1])
            return
        if self._send_status():
            return
        self._drop_fault_prefix()
        super().do_HEAD()

    def do_GET(self):
        stats = STATS.fullmatch(self.path)
        if stats:
            self._send_stats(stats[1])
            return
        if self._send_status():
            return
        if "Range" in self.headers:
            track = TRACK.fullmatch(self.path)
            if track:
                self._serve_tracked(track[1], int(track[2]) / 1000.0, track[3])
                return
            self._drop_fault_prefix()
            super().do_GET()
            return
        cut = CUT.fullmatch(self.path)
        fail = FAIL.fullmatch(self.path)
        empty = EMPTY.fullmatch(self.path)
        if cut:
            due = _count_get(self.path) <= int(cut[1])
            self.path = cut[2]
            if due:
                self._send_cut()
                return
        elif fail:
            due = _count_get(self.path) == int(fail[1])
            self.path = fail[2]
            if due:
                self.send_response(HTTPStatus.INTERNAL_SERVER_ERROR)
                self.send_header("Content-Type", "text/html")
                self.send_header("Content-Length", str(len(FAIL_PAGE)))
                self.end_headers()
                self.wfile.write(FAIL_PAGE)
                return
        elif empty:
            due = _count_get(self.path) == int(empty[1])
            self.path = empty[2]
            if due:
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
        elif self.path.startswith(SLOW + "/"):
            self.path = self.path[len(SLOW) :]
            self._send_slow()
            return
        super().do_GET()

    def _serve_tracked(self, tag, delay_seconds, path):
        with _tracked_lock:
            t = _tracked[tag]
            t[0] += 1
            t[1] = max(t[1], t[0])
            t[2] += 1
        try:
            time.sleep(delay_seconds)
            self.path = path
            super().do_GET()
        finally:
            with _tracked_lock:
                _tracked[tag][0] -= 1

    def _send_stats(self, tag):
        with _tracked_lock:
            _, most, total = _tracked[tag]
        body = f"max_in_flight,range_gets\n{most},{total}\n".encode()
        size = len(body)
        m = RANGE.fullmatch(self.headers.get("Range", ""))
        if m and int(m[1]) <= int(m[2]) and int(m[1]) < size:
            # httpfs reads a small file by range too.
            first, last = int(m[1]), min(int(m[2]), size - 1)
            body = body[first : last + 1]
            self.send_response(HTTPStatus.PARTIAL_CONTENT)
            self.send_header("Content-Range", f"bytes {first}-{last}/{size}")
        else:
            self.send_response(HTTPStatus.OK)
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Content-Type", "text/csv")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _send_cut(self):
        body = self.send_head()
        if body is None:
            return
        data = body.read()
        self.wfile.write(data[: len(data) * 3 // 4])
        self.wfile.flush()
        # SO_LINGER 0 makes close() send RST: the client sees a transport error, not a clean EOF.
        self.connection.setsockopt(socket.SOL_SOCKET, socket.SO_LINGER, struct.pack("ii", 1, 0))
        self.connection.close()
        self.close_connection = True
        self._was_reset = True

    def _send_slow(self):
        body = self.send_head()
        if body is None:
            return
        data = body.read()
        try:
            self.wfile.write(data[:SLOW_FIRST_BYTES])
            self.wfile.flush()
            for i in range(SLOW_FIRST_BYTES, len(data)):
                time.sleep(SLOW_INTERVAL_SECONDS)
                self.wfile.write(data[i : i + 1])
                self.wfile.flush()
        except (BrokenPipeError, ConnectionResetError):
            # The client stopped reading, which is what the test waits for.
            self.close_connection = True

    def finish(self):
        try:
            super().finish()
        except OSError:
            if not self._was_reset:
                raise

    def send_head(self):
        path = self.translate_path(self.path)
        if not os.path.isfile(path):
            # Directory listings, redirects and 404s are unchanged.
            return super().send_head()
        with open(path, "rb") as f:
            data = f.read()
        size = len(data)
        m = RANGE.fullmatch(self.headers.get("Range", ""))
        if not m or int(m[1]) > int(m[2]):
            # A server may ignore a Range it does not handle (RFC 9110 14.2).
            body = data
            self.send_response(HTTPStatus.OK)
        elif int(m[1]) >= size:
            # What real servers answer for a range past the end.
            self.send_response(HTTPStatus.REQUESTED_RANGE_NOT_SATISFIABLE)
            self.send_header("Content-Range", f"bytes */{size}")
            self.send_header("Content-Length", "0")
            self.end_headers()
            return None
        else:
            first, last = int(m[1]), min(int(m[2]), size - 1)
            body = data[first : last + 1]
            self.send_response(HTTPStatus.PARTIAL_CONTENT)
            self.send_header("Content-Range", f"bytes {first}-{last}/{size}")
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Content-Type", self.guess_type(path))
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Last-Modified", self.date_time_string(os.stat(path).st_mtime))
        self.end_headers()
        return io.BytesIO(body)


def main():
    port, directory = int(sys.argv[1]), sys.argv[2]
    handler = functools.partial(RangeRequestHandler, directory=directory)
    http.server.ThreadingHTTPServer(("127.0.0.1", port), handler).serve_forever()


if __name__ == "__main__":
    main()
