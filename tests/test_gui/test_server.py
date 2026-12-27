"""HTTP layer: auth, Host/Origin checks, headers and API routes."""

from __future__ import annotations

import http.client
import io
import json
import re
import sys
import threading
import time
from importlib.resources import files

import pytest

from mutadock.gui.jobs import JobManager
from mutadock.gui.paths import PathPolicy
from mutadock.gui.server import GuiApp, Handler, make_server
from mutadock.gui.tools import ToolRegistry


class Client:
    def __init__(self, app):
        self.app = app
        self.port = app.port
        self.host = f"127.0.0.1:{self.port}"
        self.cookie: str | None = None

    def request(self, method, path, body=None, headers=None, *, api=True, cookie=True):
        conn = http.client.HTTPConnection("127.0.0.1", self.port, timeout=30)
        h = {"Host": self.host}
        if cookie and self.cookie:
            h["Cookie"] = self.cookie
        if api:
            h["X-Mutadock-Token"] = self.app.csrf
        data = None
        if body is not None:
            data = json.dumps(body).encode()
            h["Content-Type"] = "application/json"
            h["Origin"] = f"http://{self.host}"
        h.update(headers or {})
        h = {k: v for k, v in h.items() if v is not None}
        conn.request(method, path, body=data, headers=h)
        res = conn.getresponse()
        raw = res.read()
        conn.close()
        res.body = raw
        try:
            res.json = json.loads(raw) if raw else None
        except ValueError:
            res.json = None
        return res

    def login(self):
        res = self.request(
            "GET", f"/auth?token={self.app.token}", api=False, cookie=False
        )
        assert res.status == 303
        self.cookie = res.getheader("Set-Cookie").split(";")[0]
        return res


@pytest.fixture
def server(workdir, tmp_path):
    jobs = JobManager(tmp_path / "state", cancel_timeout=1.0)
    policy = PathPolicy(workdir, readonly_roots=[jobs.logs_dir])
    reg = ToolRegistry(policy, tools=("md_report", "md_csv_sort"))
    app = GuiApp(policy, reg, jobs)
    srv = make_server(app, port=0, quiet=True)
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    yield app
    jobs.shutdown()
    srv.shutdown()
    srv.server_close()


@pytest.fixture
def client(server):
    c = Client(server)
    c.login()
    return c


def test_auth_flow(server):
    c = Client(server)
    assert c.request("GET", "/", api=False).status == 401
    assert c.request("GET", "/api/health").status == 401
    bad = c.request("GET", "/auth?token=wrong", api=False)
    assert bad.status == 401
    res = c.login()
    cookie = res.getheader("Set-Cookie")
    assert cookie.startswith(f"mdgui_{server.port}=")
    assert "HttpOnly" in cookie and "SameSite=Strict" in cookie
    assert res.getheader("Location") == "/"
    assert c.request("GET", "/", api=False).status == 200


def test_api_requires_header(client):
    assert client.request("GET", "/api/health", api=False).status == 403
    assert client.request("GET", "/api/health").status == 200


@pytest.mark.parametrize(
    "host", ["evil.com", "evil.com:80", "127.0.0.1", "localhost:1", None]
)
def test_host_header_checked(client, host):
    res = client.request("GET", "/api/health", headers={"Host": host or ""})
    assert res.status == 403


def test_localhost_alias_allowed(client):
    res = client.request(
        "GET", "/api/health", headers={"Host": f"localhost:{client.port}"}
    )
    assert res.status == 200


@pytest.mark.parametrize("origin", ["http://evil.com", "null", None])
def test_post_requires_same_origin(client, origin):
    res = client.request(
        "POST",
        "/api/preview",
        {"tool": "md_report", "values": {}},
        headers={"Origin": origin},
    )
    assert res.status == 403


def test_post_requires_json(client):
    res = client.request(
        "POST",
        "/api/preview",
        {"tool": "md_report"},
        headers={"Content-Type": "text/plain"},
    )
    assert res.status == 400


def test_preflight_and_other_methods_refused(client):
    for m in ("OPTIONS", "PUT", "DELETE", "PATCH"):
        res = client.request(
            m,
            "/api/run",
            headers={
                "Origin": "http://evil.com",
                "Access-Control-Request-Method": "POST",
            },
        )
        assert res.status == 405
        assert res.getheader("Access-Control-Allow-Origin") is None


def test_security_headers_and_page(client):
    res = client.request("GET", "/", api=False)
    csp = res.getheader("Content-Security-Policy")
    nonce = re.search(r"'nonce-([^']+)'", csp).group(1)
    page = res.body.decode()
    assert f'nonce="{nonce}"' in page
    assert "__NONCE__" not in page and "__CSRF__" not in page
    assert client.app.csrf in page and client.app.token not in page
    assert "frame-ancestors 'none'" in csp and "default-src 'none'" in csp
    assert res.getheader("X-Frame-Options") == "DENY"
    for path in ("/", "/api/health", "/api/jobs"):
        r = client.request("GET", path)
        assert r.getheader("Cache-Control") == "no-store"
        assert r.getheader("X-Content-Type-Options") == "nosniff"
        assert not any(
            k.lower().startswith("access-control") for k, _ in r.getheaders()
        )


def test_page_has_no_inline_handlers_or_style_attributes():
    """The nonce CSP would silently block these."""
    html = files("mutadock.gui").joinpath("static/index.html").read_text("utf-8")
    assert not re.search(r"<[^>]+\son[a-z]+\s*=", html)
    assert not re.search(r"<[^>]+\sstyle\s*=", html)
    assert html.count("__NONCE__") == 2


def test_tools_health_ls(client, workdir):
    tools = client.request("GET", "/api/tools").json
    assert {t["name"] for t in tools["tools"]} == {"md_report", "md_csv_sort"}
    health = client.request("GET", "/api/health").json
    assert health["workdir"] == str(workdir) and health["max_jobs"] == 1
    ls = client.request("GET", "/api/ls").json
    assert "muts.csv" in [e["name"] for e in ls["entries"]] and ls["roots"]
    assert client.request("GET", "/api/ls?path=/etc").status == 403
    assert client.request("GET", "/api/ls?path=..").status == 403
    assert client.request("GET", "/api/nope").status == 404
    assert client.request("GET", "/static/../../etc/passwd", api=False).status == 404


def test_preview_and_invalid_run(client):
    prev = client.request(
        "POST", "/api/preview", {"tool": "md_csv_sort", "values": {"input": "muts.csv"}}
    ).json
    assert prev["ok"] and prev["display"].startswith("md_csv_sort --input ")
    bad = client.request("POST", "/api/run", {"tool": "md_csv_sort", "values": {}})
    assert bad.status == 422 and "input" in bad.json["errors"]


def test_run_real_cli_job_end_to_end(client, workdir):
    body = {
        "tool": "md_csv_sort",
        "values": {"input": "muts.csv", "output": "sorted.csv", "name": "position"},
    }
    res = client.request("POST", "/api/run", body)
    assert res.status == 201, res.json
    jid = res.json["job"]["id"]
    end = time.time() + 120
    while time.time() < end:
        job = client.request("GET", f"/api/jobs/{jid}").json
        if job["status"] in ("completed", "failed"):
            break
        time.sleep(0.2)
    log = client.request("GET", f"/api/jobs/{jid}/log?offset=0").json
    assert job["status"] == "completed", log["text"]
    assert (workdir / "sorted.csv").exists()
    assert "md_csv_sort" in log["text"]
    tail = client.request("GET", f"/api/jobs/{jid}/log?offset=tail").json
    assert tail["next_offset"] == tail["size"]
    jobs = client.request("GET", "/api/jobs").json["jobs"]
    assert jobs[0]["id"] == jid and "exec_argv" not in jobs[0]
    # Same output while active -> conflict is checked only for active jobs; a
    # finished job does not block a rerun.
    assert client.request("POST", "/api/run", body).status == 201


def test_cancel_endpoint(client):
    res = client.request("POST", "/api/jobs/" + "0" * 32 + "/cancel", {})
    assert res.status == 404


def test_request_log_redacts_query(server, monkeypatch):
    buf = io.StringIO()
    monkeypatch.setattr(sys, "stderr", buf)

    class Fake:
        server = type("S", (), {"quiet": False})()
        address_string = staticmethod(lambda: "127.0.0.1")

    Handler.log_message(
        Fake(), '"%s" %s %s', f"GET /auth?token={server.token} HTTP/1.1", "303", "-"
    )
    assert server.token not in buf.getvalue() and "/auth?…" in buf.getvalue()


def test_error_reply_closes_keepalive_connection(client):
    """A refused POST's unread body must not be parsed as the next request."""
    conn = http.client.HTTPConnection("127.0.0.1", client.port, timeout=30)
    body = json.dumps({"tool": "md_report", "values": {}}).encode()
    conn.request(
        "POST",
        "/api/preview",
        body=body,
        headers={
            "Host": client.host,
            "Cookie": client.cookie,
            "Content-Type": "application/json",
            "Origin": "http://evil.com",
            "X-Mutadock-Token": client.app.csrf,
        },
    )
    res = conn.getresponse()
    res.read()
    assert res.status == 403 and res.getheader("Connection") == "close"
    conn.close()
    ok = client.request("GET", "/api/health")
    assert ok.status == 200


def test_open_browser_never_uses_console_browser(monkeypatch):
    from mutadock.gui import server as srv

    class Lynx:
        name = "lynx"

        def open(self, url):  # pragma: no cover - must not be called
            raise AssertionError("console browser launched")

    monkeypatch.setattr(srv, "_is_wsl", lambda: False)
    monkeypatch.setattr(srv.webbrowser, "get", lambda: Lynx())
    assert srv.open_browser("http://127.0.0.1:1/") is False


# --------------------------------------------------- Stage 2: results & files
@pytest.fixture
def run_dir(workdir):
    d = workdir / "run"
    (d / "reports").mkdir(parents=True, exist_ok=True)
    (d / "prot_ddG_sorted.csv").write_text(
        "sr,pdb,chain,position,wtAA,prAA,wtProb,prProb,ddG_value\n"
        "1,prot,A,386,ASN,HIS,0.02,0.02,-26.5\n"
        "2,prot,A,221,PRO,SER,0.05,0.01,-3.5\n",
        encoding="utf-8",
    )
    (d / "reports" / "report.html").write_text(
        "<html><body><script>window.x=1</script>hi</body></html>", encoding="utf-8"
    )
    (d / "reports" / "report.pptx").write_bytes(b"PK\x03\x04pptx")
    (d / "reports" / "figures").mkdir(exist_ok=True)
    (d / "reports" / "figures" / "f1.png").write_bytes(b"\x89PNG\r\n")
    (d / "prot_Ligand_log.txt").write_text("vina log\n", encoding="utf-8")
    return d


def test_run_summary_endpoint(client, run_dir):
    res = client.request("GET", "/api/run-summary?dir=" + str(run_dir))
    assert res.status == 200
    body = res.json
    assert body["is_run"] is True
    by = {s["key"]: s for s in body["sections"]}
    assert by["single"]["status"] == "valid" and by["single"]["rows"] == 2
    assert by["double"]["status"] == "missing"
    assert body["headline"]["best_ddg"] == -26.5
    assert body["headline"]["best_affinity"] is None  # never faked as 0
    assert {r["name"] for r in body["artifacts"]["reports"]} == {
        "report.html",
        "report.pptx",
    }


def test_run_summary_rejects_outside_paths(client):
    assert client.request("GET", "/api/run-summary?dir=/etc").status == 403
    assert client.request("GET", "/api/run-summary?dir=../..").status == 403


def test_csv_endpoint_paging_and_sorting(client, run_dir):
    p = str(run_dir / "prot_ddG_sorted.csv")
    page = client.request(
        "GET", "/api/csv?path=" + p + "&limit=1&sort=ddG_value&desc=1"
    ).json
    assert page["total"] == 2 and len(page["rows"]) == 1
    assert page["rows"][0]["ddG_value"] == "-3.5"  # descending
    assert page["sorted"] is True
    nxt = client.request("GET", "/api/csv?path=" + p + "&offset=1&limit=1").json
    assert nxt["rows"][0]["position"] == "221"
    bad = client.request("GET", "/api/csv?path=" + p + "&sort=nope")
    assert bad.status == 400


def test_csv_endpoint_guards(client, run_dir, workdir):
    assert client.request("GET", "/api/csv?path=/etc/passwd").status == 403
    assert (
        client.request(
            "GET", "/api/csv?path=" + str(run_dir / "reports/report.html")
        ).status
        == 400
    )
    assert client.request("GET", "/api/csv?path=" + str(workdir)).status == 400


def test_files_serves_report_sandboxed(client, run_dir):
    res = client.request(
        "GET", "/files?path=" + str(run_dir / "reports" / "report.html"), api=False
    )
    assert res.status == 200
    assert res.getheader("Content-Type").startswith("text/html")
    csp = res.getheader("Content-Security-Policy")
    assert "sandbox allow-scripts" in csp  # opaque origin: no access to our API
    assert "allow-same-origin" not in csp
    assert res.getheader("X-Content-Type-Options") == "nosniff"
    assert b"window.x=1" in res.body


def test_files_types_and_download(client, run_dir):
    text = client.request(
        "GET", "/files?path=" + str(run_dir / "prot_Ligand_log.txt"), api=False
    )
    assert text.getheader("Content-Type").startswith("text/plain")
    png = client.request(
        "GET",
        "/files?path=" + str(run_dir / "reports" / "figures" / "f1.png"),
        api=False,
    )
    assert png.getheader("Content-Type") == "image/png"
    pptx = client.request(
        "GET", "/files?path=" + str(run_dir / "reports" / "report.pptx"), api=False
    )
    assert pptx.getheader("Content-Type") == "application/octet-stream"
    assert 'attachment; filename="report.pptx"' == pptx.getheader("Content-Disposition")
    forced = client.request(
        "GET",
        "/files?path=" + str(run_dir / "reports" / "report.html") + "&download=1",
        api=False,
    )
    assert forced.getheader("Content-Type") == "application/octet-stream"
    # A forced download is not the sandboxed report document; it still gets
    # the restrictive non-report policy.
    assert forced.getheader("Content-Security-Policy").startswith("sandbox;")


def test_files_requires_auth_and_stays_in_roots(server, run_dir):
    anon = Client(server)
    res = anon.request(
        "GET",
        "/files?path=" + str(run_dir / "prot_ddG_sorted.csv"),
        api=False,
        cookie=False,
    )
    assert res.status == 401
    anon.login()
    assert anon.request("GET", "/files?path=/etc/passwd", api=False).status == 403
    assert anon.request("GET", "/files?path=" + str(run_dir), api=False).status == 400
    assert anon.request("GET", "/files?path=", api=False).status == 400


def test_files_rejects_oversized(client, run_dir, monkeypatch):
    from mutadock.gui import server as srv

    monkeypatch.setattr(srv, "MAX_FILE_BYTES", 4)
    res = client.request(
        "GET", "/files?path=" + str(run_dir / "prot_ddG_sorted.csv"), api=False
    )
    assert res.status == 413


def test_job_log_dir_is_viewable_but_not_a_tool_input(client, server, run_dir):
    """Logs can be read through /files; they cannot be fed to a CLI."""
    job = server.jobs.submit(
        tool="md_csv_sort",
        exec_argv=[sys.executable, "-c", "print('x')"],
        cwd=str(run_dir),
        category="light",
    )
    log = server.jobs.log_path(job.id)
    for _ in range(100):
        if log.exists():
            break
        time.sleep(0.05)
    assert client.request("GET", "/files?path=" + str(log), api=False).status == 200
    prep = server.registry.prepare("md_csv_sort", {"input": str(log)})
    assert "input" in prep.errors


def test_report_iframe_is_sandboxed_without_same_origin():
    """The client must never grant the report iframe our origin."""
    html = files("mutadock.gui").joinpath("static/index.html").read_text("utf-8")
    frame = re.search(r'h\("iframe",\s*\{([^}]*)\}', html)
    assert frame, "report iframe not found"
    attrs = frame.group(1)
    assert 'sandbox: "allow-scripts allow-downloads allow-popups"' in attrs
    assert "allow-same-origin" not in attrs
    # The viewer must go through /files, never embed a filesystem path directly.
    assert "src: fileUrl(" in attrs


def test_svg_cannot_script_in_our_origin(client, run_dir):
    """An SVG opened top-level must not run scripts with our cookie."""
    svg = run_dir / "reports" / "figures" / "evil.svg"
    svg.write_text(
        '<svg xmlns="http://www.w3.org/2000/svg"><script>fetch("/api/health")'
        "</script></svg>",
        encoding="utf-8",
    )
    res = client.request("GET", "/files?path=" + str(svg), api=False)
    assert res.status == 200
    assert res.getheader("Content-Type") == "image/svg+xml"
    csp = res.getheader("Content-Security-Policy")
    assert csp.startswith("sandbox;") and "default-src 'none'" in csp
    assert "connect-src" not in csp  # default-src 'none' already blocks fetch


def test_open_results_dir_is_a_real_run_folder(client, run_dir):
    """Every tool's results_dir must be openable by /api/run-summary."""
    cases = [
        ("md_report", {"dir": str(run_dir)}),
        (
            "md_csv_sort",
            {
                "input": str(run_dir / "prot_ddG_sorted.csv"),
                "output": str(run_dir / "sorted2.csv"),
            },
        ),
    ]
    for tool, values in cases:
        res = client.request(
            "POST", "/api/run", {"tool": tool, "values": values, "cwd": str(run_dir)}
        )
        assert res.status == 201, res.json
        job = res.json["job"]
        assert job["results_dir"] == str(run_dir), tool
        summary = client.request("GET", "/api/run-summary?dir=" + job["results_dir"])
        assert summary.status == 200 and summary.json["is_run"], tool


def test_summary_skips_symlinks_leaving_the_roots(client, run_dir, tmp_path):
    secret = tmp_path / "outside_ddG_sorted.csv"
    secret.write_text(
        "sr,pdb,chain,position,wtAA,prAA,wtProb,prProb,ddG_value\n"
        "1,x,A,1,GLY,ALA,0.1,0.1,-99.0\n",
        encoding="utf-8",
    )
    (run_dir / "leak_ddG_sorted.csv").symlink_to(secret)
    body = client.request("GET", "/api/run-summary?dir=" + str(run_dir)).json
    single = next(s for s in body["sections"] if s["key"] == "single")
    assert "leak_ddG_sorted.csv" not in (single["file"] or "")
    assert all("outside" not in f for f in single["files"])
    assert (
        client.request(
            "GET", "/api/csv?path=" + str(run_dir / "leak_ddG_sorted.csv")
        ).status
        == 403
    )


# ------------------------------------------------------- Stage 3: UI contract
def _page_source() -> str:
    return files("mutadock.gui").joinpath("static/index.html").read_text("utf-8")


def test_theme_override_follows_the_artifact_contract():
    """System preference by default; an explicit choice must win both ways."""
    html = _page_source()
    assert (
        '@media (prefers-color-scheme: dark) {\n  :root:not([data-theme="light"])'
        in html
    )
    assert ':root[data-theme="dark"] {' in html
    assert "body { margin: 0; background: var(--bg)" in html.replace("html, ", "")


def test_browser_storage_is_always_guarded():
    """localStorage throws in private windows; every access must be wrapped."""
    html = _page_source()
    body = html.split("<script", 1)[1]
    # Direct calls are confined to the lsGet/lsSet/lsDel helpers, which catch.
    assert body.count("localStorage.") == 3
    for helper in ("function lsGet", "function lsSet", "function lsDel"):
        block = body.split(helper, 1)[1].split("\nfunction ", 1)[0]
        assert "try {" in block and "catch" in block


def test_saved_form_values_are_filtered_against_the_live_spec():
    """A stale browser store must not resurrect a renamed or removed flag."""
    body = _page_source().split("function restoreForm", 1)[1].split("\nfunction ", 1)[0]
    assert "initialValues(spec)" in body
    assert "for (const f of spec.fields)" in body
    assert "if (!(f.dest in saved)) continue;" in body


def test_about_tab_reports_a_version_mismatch():
    html = _page_source()
    assert 'id="view-about"' in html and "function renderAbout" in html
    assert "hd.mutadock.package !== hd.mutadock.installed" in html


def test_reset_clears_stored_values_not_just_the_form():
    body = _page_source().split("function resetForm", 1)[1].split("\nfunction ", 1)[0]
    assert "lsDel(formKey(tool))" in body
    assert "initialValues(" in body


def test_restored_form_shows_the_group_option_it_will_actually_use():
    """Otherwise a reload shows "PDB ID" selected while --input is sent."""
    html = _page_source()
    assert "function groupsFromValues(spec, values)" in html
    select_tool = html.split("function selectTool", 1)[1].split("\nfunction ", 1)[0]
    assert "groupsFromValues(spec, S.values[name])" in select_tool
    assert "initialGroups(spec)" not in select_tool
    reuse = html.split("function reuseJob", 1)[1].split("\nfunction ", 1)[0]
    assert "groupsFromValues(spec, S.values[j.tool])" in reuse


def test_saved_forms_are_scoped_to_the_working_directory():
    """One port is one browser origin, so projects must not share saved paths."""
    html = _page_source()
    body = html.split("function formKey", 1)[1].split("\n", 1)[0]
    assert "S.workdir" in body
    assert "FORM_KEY + tool" not in html
