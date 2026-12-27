################################################################################
#                           PROJECT INFORMATION                                #
#                              Name: MUTADOCK                                  #
#                           Author: Naisarg Patel                              #
#                                                                              #
#       Copyright (C) 2026 Naisarg Patel (https://github.com/naisarg14)        #
#                                                                              #
#          Project: https://github.com/naisarg14/mutadock                      #
#                                                                              #
#   This program is free software; you can redistribute it and/or modify it    #
#  under the terms of the GNU General Public License version 3 as published    #
#  by the Free Software Foundation.                                            #
#                                                                              #
#  This program is distributed in the hope that it will be useful, but         #
#  WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY  #
#  or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License    #
#  for more details.                                                           #
################################################################################
"""``md_gui`` — local, offline web front-end for the MUTADOCK command-line tools.

A stdlib :class:`~http.server.ThreadingHTTPServer` bound to loopback serves one
self-contained page and a small JSON API. The page fills in forms; the server
validates them against each CLI's own argparse parser and runs the real CLI
entry point as a subprocess (see :mod:`mutadock.gui.jobs`).

Security model (protects against *other* web pages and DNS rebinding — the GUI
deliberately runs commands with the local user's own permissions):

* loopback bind only; strict ``Host`` check;
* a one-time token in the printed URL is exchanged at ``/auth`` for an
  ``HttpOnly; SameSite=Strict`` session cookie (named per port);
* every ``/api`` call also needs the ``X-Mutadock-Token`` header (a custom
  header forces a CORS preflight, which is never approved); POSTs need a
  same-origin ``Origin`` and a JSON body;
* no CORS headers; ``Cache-Control: no-store``; nonce-based CSP on the page;
* every path is checked by :class:`~mutadock.gui.paths.PathPolicy`.
"""

from __future__ import annotations

import argparse
import hmac
import json
import os
import platform
import re
import secrets
import shutil
import signal
import subprocess
import sys
import threading
import webbrowser
from http import HTTPStatus
from http.cookies import CookieError, SimpleCookie
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from importlib.resources import files
from pathlib import Path
from typing import Any
from urllib.parse import parse_qs, urlsplit

from . import results
from .jobs import JobError, JobManager, StateLocked
from .paths import PathError, PathPolicy
from .tools import ToolRegistry

__all__ = ["GuiApp", "make_server", "main", "GUI_VERSION"]

GUI_VERSION = "0.1.0"
MAX_BODY = 1024 * 1024
_JOB_ROUTE = re.compile(r"^/api/jobs/([0-9a-f]{32})(/log|/cancel)?$")
_REDACT = re.compile(r"\?[^ \"]*")
#: Largest file /files will inline into a response.
MAX_FILE_BYTES = 64 * 1024 * 1024
_TEXT_SUFFIXES = frozenset(
    {
        ".txt",
        ".log",
        ".csv",
        ".tsv",
        ".json",
        ".md",
        ".pdb",
        ".pdbqt",
        ".sdf",
        ".mol2",
        ".cif",
        ".conf",
        ".cfg",
        ".yaml",
        ".yml",
    }
)
_IMAGE_TYPES = {
    ".png": "image/png",
    ".jpg": "image/jpeg",
    ".jpeg": "image/jpeg",
    ".gif": "image/gif",
    ".svg": "image/svg+xml",
    ".webp": "image/webp",
}


def _safe_filename(name: str) -> str:
    """Quote-safe ASCII filename for a Content-Disposition header."""
    cleaned = re.sub(r'[\\"\r\n]', "_", name)
    return cleaned.encode("ascii", "replace").decode("ascii") or "download"


def _mutadock_versions() -> dict[str, str]:
    import importlib.metadata as md

    import mutadock

    try:
        installed = md.version("mutadock")
    except md.PackageNotFoundError:
        installed = "not installed"
    return {"package": getattr(mutadock, "__version__", "?"), "installed": installed}


class GuiApp:
    """Shared state for one md_gui server."""

    def __init__(
        self,
        policy: PathPolicy,
        registry: ToolRegistry,
        jobs: JobManager,
        *,
        port: int = 0,
    ) -> None:
        self.policy = policy
        self.registry = registry
        self.jobs = jobs
        self.port = port
        self.token = secrets.token_urlsafe(32)  # one-time-ish URL secret
        self.session = secrets.token_urlsafe(32)  # cookie value
        self.csrf = secrets.token_urlsafe(32)  # X-Mutadock-Token value
        self._page_template = (
            files("mutadock.gui").joinpath("static/index.html").read_text("utf-8")
        )

    @property
    def cookie_name(self) -> str:
        return f"mdgui_{self.port}"

    def allowed_hosts(self) -> set[str]:
        return {f"127.0.0.1:{self.port}", f"localhost:{self.port}"}

    def url(self) -> str:
        return f"http://127.0.0.1:{self.port}/auth?token={self.token}"

    def render_page(self, nonce: str) -> bytes:
        page = self._page_template.replace("__NONCE__", nonce).replace(
            "__CSRF__", self.csrf
        )
        return page.encode("utf-8")

    def health(self) -> dict:
        return {
            "gui_version": GUI_VERSION,
            "mutadock": _mutadock_versions(),
            "python": sys.executable,
            "python_version": platform.python_version(),
            "platform": platform.platform(),
            "workdir": str(self.policy.workdir),
            "roots": self.policy.roots(),
            "max_jobs": self.jobs.max_jobs,
            "state_dir": str(self.jobs.state_dir),
            "pid": os.getpid(),
        }


class Handler(BaseHTTPRequestHandler):
    server_version = "md_gui"
    sys_version = ""
    protocol_version = "HTTP/1.1"

    @property
    def app(self) -> GuiApp:
        return self.server.app  # type: ignore[attr-defined]

    # ----------------------------------------------------------------- logging
    def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
        if getattr(self.server, "quiet", False):
            return
        msg = _REDACT.sub("?…", format % args)
        sys.stderr.write(f"[md_gui] {self.address_string()} {msg}\n")

    # ----------------------------------------------------------------- helpers
    def _send(
        self,
        status: int,
        body: bytes,
        content_type: str,
        headers: dict[str, str] | None = None,
    ) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Cross-Origin-Opener-Policy", "same-origin")
        self.send_header("Cross-Origin-Resource-Policy", "same-origin")
        for k, v in (headers or {}).items():
            self.send_header(k, v)
        if status >= 400:
            # Error replies may leave an unread request body on a keep-alive
            # connection; close it so the leftovers are not parsed as a request.
            self.send_header("Connection", "close")
            self.close_connection = True
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _json(self, status: int, payload: Any) -> None:
        self._send(
            status,
            json.dumps(payload).encode("utf-8"),
            "application/json; charset=utf-8",
        )

    def _error(self, status: int, message: str, **extra: Any) -> None:
        self._json(status, {"error": message, **extra})

    def _text(self, status: int, message: str) -> None:
        self._send(status, message.encode("utf-8"), "text/plain; charset=utf-8")

    def _host_ok(self) -> bool:
        return self.headers.get("Host", "") in self.app.allowed_hosts()

    def _cookie_ok(self) -> bool:
        raw = self.headers.get("Cookie")
        if not raw:
            return False
        try:
            jar = SimpleCookie(raw)
        except CookieError:
            return False
        morsel = jar.get(self.app.cookie_name)
        if morsel is None:
            return False
        return hmac.compare_digest(morsel.value.encode(), self.app.session.encode())

    def _api_ok(self) -> bool:
        tok = self.headers.get("X-Mutadock-Token", "")
        return hmac.compare_digest(tok.encode(), self.app.csrf.encode())

    def _origin_ok(self) -> bool:
        origin = self.headers.get("Origin")
        return origin is not None and origin == f"http://{self.headers.get('Host')}"

    def _read_json(self) -> Any:
        ctype = self.headers.get("Content-Type", "").split(";")[0].strip().lower()
        if ctype != "application/json":
            raise ValueError("Content-Type must be application/json")
        try:
            length = int(self.headers.get("Content-Length", "0"))
        except ValueError:
            raise ValueError("Bad Content-Length") from None
        if length < 0 or length > MAX_BODY:
            raise ValueError("Request body too large")
        data = self.rfile.read(length) if length else b"{}"
        return json.loads(data.decode("utf-8"))

    # ------------------------------------------------------------------ verbs
    def do_GET(self) -> None:  # noqa: N802
        self._dispatch("GET")

    def do_HEAD(self) -> None:  # noqa: N802
        self._dispatch("GET")

    def do_POST(self) -> None:  # noqa: N802
        self._dispatch("POST")

    def _not_allowed(self) -> None:
        # Covers OPTIONS (CORS preflight), PUT, DELETE, ...: never approved.
        self._send(
            HTTPStatus.METHOD_NOT_ALLOWED,
            b"",
            "text/plain",
            {"Allow": "GET, HEAD, POST"},
        )

    do_OPTIONS = do_PUT = do_DELETE = do_PATCH = _not_allowed  # noqa: N815

    def _dispatch(self, method: str) -> None:
        if not self._host_ok():
            return self._text(HTTPStatus.FORBIDDEN, "Forbidden host.")
        parts = urlsplit(self.path)
        path, query = parts.path, parse_qs(parts.query)

        if path == "/auth" and method == "GET":
            return self._auth(query)
        if not self._cookie_ok():
            if path.startswith("/api/"):
                return self._error(HTTPStatus.UNAUTHORIZED, "Not authenticated.")
            return self._text(
                HTTPStatus.UNAUTHORIZED,
                "md_gui: not authenticated. Open the URL printed in the terminal "
                "where md_gui is running.",
            )
        if path in ("/", "/index.html") and method == "GET":
            return self._page()
        if path == "/files" and method == "GET":
            try:
                return self._file(query)
            except PathError as e:
                return self._text(e.status, str(e))
        if path == "/favicon.ico":
            return self._send(HTTPStatus.NO_CONTENT, b"", "image/x-icon")
        if not path.startswith("/api/"):
            return self._text(HTTPStatus.NOT_FOUND, "Not found.")
        if not self._api_ok():
            return self._error(HTTPStatus.FORBIDDEN, "Missing or bad API token.")
        if method == "POST" and not self._origin_ok():
            return self._error(HTTPStatus.FORBIDDEN, "Cross-origin request refused.")
        try:
            return self._api(method, path, query)
        except PathError as e:
            return self._error(e.status, str(e))
        except JobError as e:
            return self._error(e.status, str(e))
        except ValueError as e:
            return self._error(HTTPStatus.BAD_REQUEST, str(e))

    # ------------------------------------------------------------------- auth
    def _auth(self, query: dict) -> None:
        token = (query.get("token") or [""])[0]
        if not hmac.compare_digest(token.encode(), self.app.token.encode()):
            return self._text(
                HTTPStatus.UNAUTHORIZED,
                "md_gui: invalid token. Use the URL printed in the terminal.",
            )
        cookie = (
            f"{self.app.cookie_name}={self.app.session}; HttpOnly; "
            "SameSite=Strict; Path=/"
        )
        self._send(
            HTTPStatus.SEE_OTHER,
            b"",
            "text/plain",
            {"Location": "/", "Set-Cookie": cookie},
        )

    def _page(self) -> None:
        nonce = secrets.token_urlsafe(16)
        csp = (
            "default-src 'none'; "
            f"script-src 'nonce-{nonce}'; style-src 'nonce-{nonce}'; "
            "connect-src 'self'; img-src 'self' data:; frame-src 'self'; "
            "base-uri 'none'; form-action 'none'; frame-ancestors 'none'"
        )
        self._send(
            HTTPStatus.OK,
            self.app.render_page(nonce),
            "text/html; charset=utf-8",
            {"Content-Security-Policy": csp, "X-Frame-Options": "DENY"},
        )

    # ------------------------------------------------------------------ files
    def _file(self, query: dict) -> None:
        """Serve one result file read-only.

        A MUTADOCK ``report.html`` is self-contained but carries inline
        scripts (NGL) and must not be able to reach this server's API, so it is
        served with a ``sandbox`` CSP: the browser gives it an opaque origin
        with no access to the session cookie, while scripts and WebGL still
        work. Everything else is served as plain text or as a download; nothing
        is ever served as a type the browser would execute in *our* origin.
        """
        raw = (query.get("path") or [""])[0]
        target = self.app.policy.resolve_existing(raw, kind="file")
        suffix = target.suffix.lower()
        try:
            size = target.stat().st_size
            if size > MAX_FILE_BYTES:
                return self._text(
                    HTTPStatus.REQUEST_ENTITY_TOO_LARGE,
                    f"{target.name} is {size / 1e6:.1f} MB; too large to serve "
                    "in the browser. Open it from the filesystem instead.",
                )
            body = target.read_bytes()
        except OSError as e:
            return self._text(HTTPStatus.NOT_FOUND, f"Cannot read file: {e}")

        headers: dict[str, str] = {}
        download = (query.get("download") or ["0"])[0] == "1"
        if suffix in (".html", ".htm") and not download:
            ctype = "text/html; charset=utf-8"
            headers["Content-Security-Policy"] = (
                "sandbox allow-scripts allow-downloads allow-popups; "
                "frame-ancestors 'self'"
            )
        else:
            if suffix in _IMAGE_TYPES and not download:
                ctype = _IMAGE_TYPES[suffix]
            elif suffix in _TEXT_SUFFIXES and not download:
                ctype = "text/plain; charset=utf-8"
            else:
                ctype = "application/octet-stream"
                headers["Content-Disposition"] = (
                    f'attachment; filename="{_safe_filename(target.name)}"'
                )
            # An SVG opened top-level would otherwise run its own scripts in
            # this origin and could reach the API with our cookie. Sandbox
            # every non-report response; <img> rendering is unaffected.
            headers["Content-Security-Policy"] = (
                "sandbox; default-src 'none'; img-src 'self' data:; "
                "style-src 'unsafe-inline'"
            )
        self._send(HTTPStatus.OK, body, ctype, headers)

    # -------------------------------------------------------------------- api
    def _api(self, method: str, path: str, query: dict) -> None:
        app = self.app
        q = {k: v[0] for k, v in query.items()}
        if method == "GET":
            if path == "/api/health":
                return self._json(HTTPStatus.OK, app.health())
            if path == "/api/tools":
                return self._json(
                    HTTPStatus.OK,
                    {
                        "tools": app.registry.public_specs(),
                        "workdir": str(app.policy.workdir),
                    },
                )
            if path == "/api/jobs":
                return self._json(HTTPStatus.OK, {"jobs": app.jobs.list_jobs()})
            if path == "/api/ls":
                listing = app.policy.list_dir(
                    q.get("path") or None, show_hidden=q.get("hidden") == "1"
                )
                listing["roots"] = app.policy.roots()
                return self._json(HTTPStatus.OK, listing)
            if path == "/api/run-summary":
                run_dir = app.policy.resolve_existing(
                    q.get("dir") or app.policy.workdir, kind="dir"
                )
                return self._json(
                    HTTPStatus.OK,
                    results.run_summary(
                        run_dir,
                        allowed=app.policy.may_read,
                        active=app.jobs.writes_to(run_dir),
                    ),
                )
            if path == "/api/csv":
                csv_path = app.policy.resolve_existing(q.get("path", ""), kind="file")
                if csv_path.suffix.lower() != ".csv":
                    raise ValueError("Not a CSV file.")
                try:
                    page = results.read_csv_page(
                        csv_path,
                        offset=int(q.get("offset") or 0),
                        limit=int(q.get("limit") or 100),
                        sort=q.get("sort") or None,
                        desc=q.get("desc") == "1",
                    )
                except OSError as e:
                    raise ValueError(f"Cannot read CSV: {e}") from None
                return self._json(HTTPStatus.OK, page)
            m = _JOB_ROUTE.match(path)
            if m and m.group(2) is None:
                return self._json(HTTPStatus.OK, app.jobs.get(m.group(1)).public())
            if m and m.group(2) == "/log":
                raw = q.get("offset")
                offset = None if raw is None or raw in ("", "tail") else int(raw)
                limit = int(q.get("limit") or 256 * 1024)
                return self._json(
                    HTTPStatus.OK, app.jobs.read_log(m.group(1), offset, limit)
                )
            return self._error(HTTPStatus.NOT_FOUND, "Unknown endpoint.")

        # POST
        if path in ("/api/preview", "/api/validate", "/api/run"):
            body = self._read_json()
            if not isinstance(body, dict):
                raise ValueError("JSON object expected")
            prep = app.registry.prepare(
                str(body.get("tool", "")), body.get("values") or {}, body.get("cwd")
            )
            if path != "/api/run":
                return self._json(HTTPStatus.OK, prep.to_json())
            if not prep.ok:
                return self._json(HTTPStatus.UNPROCESSABLE_ENTITY, prep.to_json())
            job = app.jobs.submit(
                tool=prep.tool,
                exec_argv=prep.exec_argv,
                args=prep.args,
                display=prep.display,
                cwd=prep.cwd,
                category=prep.category,
                output=prep.output,
                results_dir=prep.results_dir,
                values=body.get("values") or {},
            )
            return self._json(HTTPStatus.CREATED, {"job": job.public()})
        m = _JOB_ROUTE.match(path)
        if m and m.group(2) == "/cancel":
            self._read_json()  # enforce JSON content type
            return self._json(HTTPStatus.OK, app.jobs.cancel(m.group(1)).public())
        return self._error(HTTPStatus.NOT_FOUND, "Unknown endpoint.")


class GuiServer(ThreadingHTTPServer):
    daemon_threads = True
    allow_reuse_address = False

    def __init__(self, addr, app: GuiApp, quiet: bool = False) -> None:
        super().__init__(addr, Handler)
        self.app = app
        self.quiet = quiet
        app.port = self.server_address[1]


def make_server(
    app: GuiApp, host: str = "127.0.0.1", port: int = 8765, quiet: bool = False
) -> GuiServer:
    """Bind on *port*, falling back to a free port if it is taken."""
    try:
        return GuiServer((host, port), app, quiet)
    except OSError:
        if port == 0:
            raise
        return GuiServer((host, 0), app, quiet)


_CONSOLE_BROWSERS = {"www-browser", "lynx", "links", "elinks", "w3m"}


def _is_wsl() -> bool:
    return "microsoft" in platform.release().lower()


def open_browser(url: str) -> bool:
    """Open *url* in a graphical browser; never a console one.

    Under WSL the Windows default browser is used (``wslview`` or
    ``explorer.exe``) because ``xdg-open`` there is usually unconfigured.
    Returns ``False`` when nothing suitable was launched (the URL is printed
    anyway).
    """
    if _is_wsl():
        for cmd in (["wslview", url], ["explorer.exe", url]):
            if shutil.which(cmd[0]):
                try:
                    subprocess.Popen(
                        cmd,
                        stdin=subprocess.DEVNULL,
                        stdout=subprocess.DEVNULL,
                        stderr=subprocess.DEVNULL,
                    )
                    return True
                except OSError:
                    continue
        return False
    try:
        browser = webbrowser.get()
    except webbrowser.Error:
        return False
    if getattr(browser, "name", "") in _CONSOLE_BROWSERS:
        return False  # would take over the server's terminal
    try:
        return bool(browser.open(url))
    except Exception:  # noqa: BLE001 - headless: the printed URL suffices
        return False


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="md_gui",
        description="Local, offline web GUI for the MUTADOCK command-line tools.",
        epilog="Part of mutadock library. Written by Naisarg Patel "
        "(https://github.com/naisarg14)",
    )
    p.add_argument(
        "-w",
        "--workdir",
        default=".",
        metavar="DIR",
        help="Working directory: default cwd for jobs and root of the file "
        "browser (default: current directory).",
    )
    p.add_argument(
        "--allow-dir",
        action="append",
        default=[],
        metavar="DIR",
        help="Extra directory the GUI may read inputs from / write outputs to. "
        "Repeatable.",
    )
    p.add_argument("--port", type=int, default=8765, help="Port (default: 8765).")
    p.add_argument(
        "--host",
        default="127.0.0.1",
        help="Bind address (default: 127.0.0.1). Non-loopback needs --unsafe-host.",
    )
    p.add_argument(
        "--unsafe-host",
        action="store_true",
        help="Allow a non-loopback --host. Anyone who can reach it and has the "
        "token can run commands as you.",
    )
    p.add_argument(
        "--state-dir",
        default=str(Path.home() / ".mutadock" / "gui"),
        metavar="DIR",
        help="Where job history and logs live (default: ~/.mutadock/gui).",
    )
    p.add_argument(
        "--max-jobs",
        type=int,
        default=1,
        metavar="N",
        help="Maximum concurrent compute jobs (default: 1). Reports and CSV "
        "utilities do not count.",
    )
    p.add_argument(
        "--no-browser", action="store_true", help="Do not open a browser tab."
    )
    p.add_argument(
        "-q", "--quiet", action="store_true", help="Do not log HTTP requests."
    )
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    """CLI entry point for ``md_gui``."""
    args = _parse_args(argv)
    if args.host not in ("127.0.0.1", "localhost") and not args.unsafe_host:
        sys.exit("md_gui binds to 127.0.0.1 only; pass --unsafe-host to override.")

    state_dir = Path(args.state_dir).expanduser()
    try:
        jobs = JobManager(state_dir, max_jobs=args.max_jobs)
    except StateLocked as e:
        sys.exit(str(e))

    try:
        policy = PathPolicy(
            Path(args.workdir).expanduser(),
            [Path(d).expanduser() for d in args.allow_dir],
            readonly_roots=[jobs.logs_dir],
        )
        print("md_gui: loading tool definitions…", flush=True)
        registry = ToolRegistry(policy)
        app = GuiApp(policy, registry, jobs)
        server = make_server(app, args.host, args.port, quiet=args.quiet)
    except (PathError, OSError, FileNotFoundError) as e:
        jobs.shutdown()
        sys.exit(f"md_gui: {e}")
    except BaseException:
        jobs.shutdown()
        raise

    for spec in registry.public_specs():
        if not spec["available"]:
            print(f"md_gui: {spec['name']} unavailable: {spec['error']}", flush=True)

    stop = threading.Event()

    def _on_signal(signum, _frame) -> None:  # noqa: ANN001
        stop.set()

    signal.signal(signal.SIGINT, _on_signal)
    if hasattr(signal, "SIGTERM"):
        signal.signal(signal.SIGTERM, _on_signal)
    if hasattr(signal, "SIGBREAK"):
        signal.signal(signal.SIGBREAK, _on_signal)

    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    url = app.url()
    print(
        "\nMUTADOCK GUI is running. Open this URL in your browser "
        "(keep it private — it grants access):\n\n"
        f"    {url}\n\n"
        f"Working directory: {policy.workdir}\n"
        "Press Ctrl+C to stop (running jobs will be cancelled).\n",
        flush=True,
    )
    if not args.no_browser and not open_browser(url):
        print("md_gui: could not open a browser; open the URL above.", flush=True)
    try:
        while not stop.wait(0.5):
            pass
    finally:
        print("\nmd_gui: stopping — cancelling running jobs…", flush=True)
        jobs.shutdown()
        server.shutdown()
        server.server_close()
        print("md_gui: stopped.", flush=True)


if __name__ == "__main__":
    main()
