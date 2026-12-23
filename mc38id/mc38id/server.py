"""Stdlib HTTP server for the mc38id web UI and JSON API.

Run with:  bash mc38id/run.sh [--host 127.0.0.1] [--port 8765]
Static files are served from mc38id/web/ at "/".
JSON endpoints live under "/api/" and are registered in ROUTES below.

Exit codes: 0 normal, 1 generic bind failure, 3 sandbox blocked port binding (EPERM).
"""

import argparse
import errno
import json
import mimetypes
import sys
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, unquote, urlparse

from . import api, config

EXIT_OK = 0
EXIT_BIND_GENERIC = 1
EXIT_SANDBOX_EPERM = 3


# ---------------------------------------------------------------------------
# API routes
# ---------------------------------------------------------------------------
# ROUTES maps a path to (allowed_methods, handler).
#   - A key ending in "/" is a prefix route; the remainder of the URL path is
#     passed to the handler as `arg` (URL-decoded). Example: "/api/evidence/".
#   - Other keys are exact matches; `arg` is None.
#   - handler(arg, query, body) -> (http_status, payload_dict)
#     `query` is the parsed query string (dict of lists, from parse_qs).
#     `body` is the parsed JSON object from a POST/PUT body, or {} when the request has no
#     body. It is {} for every other method. Handlers that do not read a body still accept it.
#   - Malformed or oversized bodies are answered here with 4xx and never reach a handler.

MAX_BODY_BYTES = 1024 * 1024  # larger request bodies get 413
BODY_METHODS = ("POST", "PUT")

ROUTES = {
    "/api/status": (("GET",), api.status_handler),
    "/api/panels": (("GET",), api.panels_handler),
    "/api/check": (("POST",), api.check_handler),
    "/api/evidence/": (("GET",), api.evidence_handler),
}


def _find_route(path):
    """Return (methods, handler, arg) for an /api/ path, or None."""
    if path in ROUTES:
        methods, handler = ROUTES[path]
        return methods, handler, None
    for key, (methods, handler) in ROUTES.items():
        if key.endswith("/") and path.startswith(key) and len(path) > len(key):
            return methods, handler, unquote(path[len(key):])
    return None


# ---------------------------------------------------------------------------
# HTTP handler
# ---------------------------------------------------------------------------

class Handler(BaseHTTPRequestHandler):
    server_version = "mc38id"

    def do_GET(self):
        self._dispatch("GET")

    def do_POST(self):
        self._dispatch("POST")

    def do_PUT(self):
        self._dispatch("PUT")

    def _dispatch(self, method):
        parsed = urlparse(self.path)
        if parsed.path.startswith("/api/"):
            self._api(method, parsed.path, parse_qs(parsed.query))
        elif method != "GET":
            self._send_json(405, {"error": "method not allowed"})
        else:
            self._static(parsed.path)

    def _api(self, method, path, query):
        found = _find_route(path)
        if found is None:
            self._send_json(404, {"error": "no such endpoint", "path": path})
            return
        methods, handler, arg = found
        if method not in methods:
            self._send_json(405, {"error": "method not allowed", "allowed": list(methods)})
            return
        body, failure = self._read_body() if method in BODY_METHODS else ({}, None)
        if failure is not None:
            self._send_json(*failure)
            return
        try:
            status, payload = handler(arg, query, body)
        except Exception as exc:  # report, never leak a traceback to the browser
            status, payload = 500, {"error": "internal error", "detail": str(exc)}
        self._send_json(status, payload)

    def _read_body(self):
        """Parse the JSON object sent with a POST or PUT.

        Returns (body, None), or (None, (http_status, payload)) for the 4xx to send. Never raises.
        A request with no body gives {}, so handlers fall back to the query string.
        """
        raw_length = self.headers.get("Content-Length")
        if raw_length is None:
            if self.headers.get("Transfer-Encoding"):
                return None, (411, {"error": "length required",
                                    "detail": "send a Content-Length header; chunked bodies are not supported"})
            return {}, None
        try:
            length = int(raw_length)
        except ValueError:
            length = -1
        if length < 0:
            return None, (400, {"error": "invalid Content-Length", "detail": "must be a non-negative integer"})
        if length > MAX_BODY_BYTES:
            return None, (413, {"error": "request body too large", "detail": f"limit is {MAX_BODY_BYTES} bytes"})
        if length == 0:
            return {}, None
        ctype = (self.headers.get("Content-Type") or "").split(";", 1)[0].strip().lower()
        if ctype != "application/json":
            return None, (415, {"error": "unsupported media type", "detail": "send the body as application/json"})
        try:
            raw = self.rfile.read(length)
        except OSError as exc:
            return None, (400, {"error": "could not read request body", "detail": str(exc)})
        if len(raw) != length:
            return None, (400, {"error": "incomplete request body", "detail": f"expected {length} bytes"})
        try:
            body = json.loads(raw.decode("utf-8"))
        except (ValueError, RecursionError) as exc:  # bad UTF-8 and bad JSON are both ValueError
            return None, (400, {"error": "malformed JSON body", "detail": str(exc)})
        if not isinstance(body, dict):
            return None, (400, {"error": "malformed JSON body", "detail": "the body must be a JSON object"})
        return body, None

    def _static(self, url_path):
        rel = unquote(url_path).lstrip("/") or "index.html"
        root = config.WEB_DIR.resolve()
        target = (root / rel).resolve()
        if root not in target.parents and target != root:
            self._send_json(404, {"error": "not found"})
            return
        if target.is_dir():
            target = target / "index.html"
        if not target.is_file():
            self._send_json(404, {"error": "not found", "path": url_path})
            return
        ctype = mimetypes.guess_type(str(target))[0] or "application/octet-stream"
        body = target.read_bytes()
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def _send_json(self, status, payload):
        body = json.dumps(payload, indent=2, default=str).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def _bind_failure_message(host, port, exc):
    if exc.errno == errno.EPERM:
        return (
            f"mc38id: cannot listen on {host}:{port}: {exc.strerror} (errno {exc.errno}).\n"
            "The sandbox blocked local port binding, so the web server cannot start.\n"
            "The CLI still works without a server: python -m mc38id.cli --help\n"
            "Outside the sandbox, or with local binding allowed, run again to start the server."
        )
    return (
        f"mc38id: cannot listen on {host}:{port}: {exc.strerror} (errno {exc.errno}).\n"
        "Another process may be using this port. Try --port with a different number."
    )


def serve(host, port):
    """Run the server until interrupted. Returns an exit code."""
    try:
        httpd = ThreadingHTTPServer((host, port), Handler)
    except OSError as exc:
        print(_bind_failure_message(host, port, exc), file=sys.stderr)
        return EXIT_SANDBOX_EPERM if exc.errno == errno.EPERM else EXIT_BIND_GENERIC
    actual_host, actual_port = httpd.server_address[:2]
    print(f"mc38id serving at http://{actual_host}:{actual_port}/  (Ctrl-C to stop)", flush=True)
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        httpd.server_close()
    return EXIT_OK


def main(argv=None):
    parser = argparse.ArgumentParser(prog="mc38id", description="MC38 lineage checker and evidence browser")
    parser.add_argument("--host", default="127.0.0.1", help="bind address (default 127.0.0.1)")
    parser.add_argument("--port", type=int, default=8765, help="bind port (default 8765)")
    args = parser.parse_args(argv)
    if not 1 <= args.port <= 65535:
        parser.error(f"--port must be between 1 and 65535 (got {args.port})")
    return serve(args.host, args.port)


if __name__ == "__main__":
    sys.exit(main())
