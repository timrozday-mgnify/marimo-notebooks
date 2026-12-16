"""Serve ``_site/`` locally as GitHub Pages serves it: Range requests answered (http.server's are
not; the SRAMP notebook reads SILVA's member store by range), and ``Cache-Control: no-cache`` so a
rebuild is never mixed with a cached file.

Open it at http://localhost:9000, not 127.0.0.1: MGnify's CORS policy names the one and not the other.

Run: ``uv run scripts/serve.py [--dir _site] [--port 9000]``.
"""

from __future__ import annotations

import argparse
import functools
import io
import os
import re
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent


class Handler(SimpleHTTPRequestHandler):
    def end_headers(self) -> None:
        self.send_header("Cache-Control", "no-cache")
        super().end_headers()

    def send_head(self):  # type: ignore[override]
        match = re.fullmatch(r"bytes=(\d+)-(\d+)", self.headers.get("Range", ""))
        path = self.translate_path(self.path)
        if not match or not os.path.isfile(path):
            return super().send_head()
        size = os.path.getsize(path)
        start, end = int(match[1]), min(int(match[2]), size - 1)
        with open(path, "rb") as fh:
            fh.seek(start)
            body = fh.read(end - start + 1)
        self.send_response(206)
        self.send_header("Content-Type", self.guess_type(path))
        self.send_header("Content-Range", f"bytes {start}-{end}/{size}")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        return io.BytesIO(body)


class Server(ThreadingHTTPServer):
    # marimo's page asks for hundreds of modules at once: socketserver's queue of 5 resets the rest.
    request_queue_size = 1024


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Serve _site/ locally.")
    parser.add_argument("--dir", type=Path, default=REPO / "_site")
    parser.add_argument("--port", type=int, default=9000)
    args = parser.parse_args()
    print(f"Serving {args.dir} on http://localhost:{args.port}")
    Server(("localhost", args.port), functools.partial(Handler, directory=str(args.dir))).serve_forever()
