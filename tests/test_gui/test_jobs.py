"""JobManager lifecycle, queueing, process-tree cancellation and state files."""

from __future__ import annotations

import json
import os
import signal
import subprocess
import threading
import time
from pathlib import Path

import pytest

from mutadock.gui.jobs import (
    JobError,
    JobManager,
    StateLocked,
    _pid_alive,
    read_log_chunk,
)

from .conftest import TREE_CODE, py_argv

posix_only = pytest.mark.skipif(os.name == "nt", reason="POSIX process groups")


def wait_for(pred, timeout=20.0, step=0.05):
    end = time.time() + timeout
    while time.time() < end:
        if pred():
            return True
        time.sleep(step)
    return False


def gone(pid: int) -> bool:
    """Process no longer exists (or is a zombie awaiting its reaper)."""
    if not _pid_alive(pid):
        return True
    try:
        return Path(f"/proc/{pid}/stat").read_text().split()[2] == "Z"
    except OSError:
        return True


@pytest.fixture
def mgr(tmp_path):
    m = JobManager(tmp_path / "state", max_jobs=1, cancel_timeout=1.0)
    yield m
    m.shutdown()


def submit(m, code, *extra, category="compute", output=None, cwd=None):
    return m.submit(
        tool="fake",
        exec_argv=[*py_argv(code), *extra],
        display="fake",
        cwd=str(cwd or m.state_dir),
        category=category,
        output=output,
    )


def status(m, job):
    return m.get(job.id).status


def test_completed_and_log(mgr):
    job = submit(mgr, "print('hello ünïcode')")
    assert wait_for(lambda: status(mgr, job) == "completed")
    j = mgr.get(job.id)
    assert j.returncode == 0 and j.ended >= j.started
    text = mgr.read_log(job.id, 0)["text"]
    assert "hello ünïcode" in text and "$ fake" in text and "exited with code 0" in text


def test_failed_exit_code(mgr):
    job = submit(mgr, "import sys; sys.exit(3)")
    assert wait_for(lambda: status(mgr, job) == "failed")
    assert mgr.get(job.id).returncode == 3


def test_bad_executable_fails_cleanly(mgr):
    job = mgr.submit(
        tool="x", exec_argv=["/nonexistent/binary"], cwd=str(mgr.state_dir)
    )
    assert status(mgr, job) == "failed" and "Failed to start" in mgr.get(job.id).note


def test_queue_respects_max_jobs(mgr):
    a = submit(mgr, "import time; time.sleep(1.0)")
    b = submit(mgr, "print('b')")
    assert status(mgr, a) == "running" and status(mgr, b) == "queued"
    listed = {j["id"]: j for j in mgr.list_jobs()}
    assert listed[b.id]["queue_position"] == 1
    assert wait_for(lambda: status(mgr, b) == "completed")
    assert mgr.get(b.id).started >= mgr.get(a.id).ended - 0.01


def test_light_jobs_bypass_queue(mgr):
    a = submit(mgr, "import time; time.sleep(1.0)")
    light = submit(mgr, "print('x')", category="light")
    assert status(mgr, a) == "running"
    assert status(mgr, light) in ("running", "completed")


def test_output_conflict(mgr, tmp_path):
    out = str(tmp_path / "out")
    submit(mgr, "import time; time.sleep(1.0)", output=out)
    with pytest.raises(JobError) as ei:
        submit(mgr, "print(1)", output=out)
    assert ei.value.status == 409


def test_cancel_queued(mgr):
    submit(mgr, "import time; time.sleep(1.0)")
    b = submit(mgr, "print('never')")
    mgr.cancel(b.id)
    assert status(mgr, b) == "cancelled" and mgr.get(b.id).pid is None


@posix_only
@pytest.mark.parametrize("ignore_term", [False, True])
def test_cancel_kills_whole_tree(mgr, tmp_path, ignore_term):
    pidfile = tmp_path / "child.pid"
    extra = [str(pidfile)] + (["ignore"] if ignore_term else [])
    job = submit(mgr, TREE_CODE, *extra)
    assert wait_for(lambda: pidfile.exists() and pidfile.read_text().strip())
    child = int(pidfile.read_text())
    parent = mgr.get(job.id).pid
    assert _pid_alive(child) and _pid_alive(parent)
    mgr.cancel(job.id)
    assert status(mgr, job) in ("cancelling", "cancelled")
    assert wait_for(lambda: status(mgr, job) == "cancelled")
    assert wait_for(lambda: gone(child) and gone(parent), timeout=10)


@posix_only
def test_shutdown_cancels_running_and_drops_queued(tmp_path):
    m = JobManager(tmp_path / "state", cancel_timeout=1.0)
    pidfile = tmp_path / "child.pid"
    a = submit(m, TREE_CODE, str(pidfile))
    b = submit(m, "print('queued')")
    assert wait_for(lambda: pidfile.exists() and pidfile.read_text().strip())
    child = int(pidfile.read_text())
    m.shutdown()
    assert m.get(a.id).status == "cancelled"
    assert m.get(b.id).status == "cancelled"
    assert wait_for(lambda: gone(child), timeout=10)
    assert not (tmp_path / "state" / "server.lock").exists()
    saved = {
        j["id"]: j["status"]
        for j in json.loads((tmp_path / "state" / "jobs.json").read_text())["jobs"]
    }
    assert saved == {a.id: "cancelled", b.id: "cancelled"}
    with pytest.raises(JobError):
        submit(m, "print(1)")


def test_restart_marks_unfinished_jobs_interrupted(tmp_path):
    state = tmp_path / "state"
    state.mkdir()
    jobs = [
        {
            "id": "a" * 32,
            "tool": "t",
            "args": [],
            "exec_argv": [],
            "display": "",
            "cwd": "/",
            "status": "running",
            "pid": 999999,
        },
        {
            "id": "b" * 32,
            "tool": "t",
            "args": [],
            "exec_argv": [],
            "display": "",
            "cwd": "/",
            "status": "queued",
        },
        {
            "id": "c" * 32,
            "tool": "t",
            "args": [],
            "exec_argv": [],
            "display": "",
            "cwd": "/",
            "status": "completed",
            "returncode": 0,
        },
    ]
    (state / "jobs.json").write_text(json.dumps({"version": 1, "jobs": jobs}))
    m = JobManager(state)
    try:
        assert m.get("a" * 32).status == "interrupted"
        assert "(PID 999999) may still be running" in m.get("a" * 32).note
        assert m.get("b" * 32).status == "interrupted"
        assert m.get("c" * 32).status == "completed"
    finally:
        m.shutdown()


def test_corrupt_state_is_set_aside(tmp_path):
    state = tmp_path / "state"
    state.mkdir()
    (state / "jobs.json").write_text("{not json")
    m = JobManager(state)
    try:
        assert m.list_jobs() == []
        assert list(state.glob("jobs.corrupt-*.json"))
    finally:
        m.shutdown()


def test_state_lock(tmp_path):
    state = tmp_path / "state"
    m = JobManager(state)
    try:
        # Simulate a second server: a live foreign PID in the lock file.
        (state / "server.lock").write_text(str(os.getppid()))
        with pytest.raises(StateLocked):
            JobManager(state)
    finally:
        (state / "server.lock").write_text(str(os.getpid()))
        m.shutdown()
    # Stale lock (dead PID) is taken over.
    (state / "server.lock").write_text("999999")
    m2 = JobManager(state)
    assert (state / "server.lock").read_text() == str(os.getpid())
    m2.shutdown()


def test_concurrent_submits_keep_state_valid(tmp_path):
    m = JobManager(tmp_path / "state", max_jobs=4)
    try:
        threads = [
            threading.Thread(
                target=submit, args=(m, "print(1)"), kwargs={"category": "light"}
            )
            for _ in range(12)
        ]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        assert wait_for(lambda: all(j["status"] == "completed" for j in m.list_jobs()))
        data = json.loads((tmp_path / "state" / "jobs.json").read_text())
        assert len(data["jobs"]) == 12
        assert not list((tmp_path / "state").glob("*.tmp"))
    finally:
        m.shutdown()


def test_retention_prunes_old_jobs_and_logs(tmp_path):
    m = JobManager(tmp_path / "state", max_history=3)
    try:
        ids = []
        for _ in range(5):
            j = submit(m, "print(1)", category="light")
            assert wait_for(lambda j=j: m.get(j.id).status == "completed")
            ids.append(j.id)
        submit(m, "print(1)", category="light")
        kept = {j["id"] for j in m.list_jobs()}
        assert len(kept) <= 3 + 1
        assert ids[0] not in kept and not m.log_path(ids[0]).exists()
    finally:
        m.shutdown()


def test_bad_job_ids(mgr):
    with pytest.raises(JobError):
        mgr.get("nope")
    with pytest.raises(JobError):
        mgr.log_path("../../etc")


# ------------------------------------------------------------------ log reads
def test_log_chunk_never_splits_utf8(tmp_path):
    p = tmp_path / "x.log"
    data = ("a" + "é" * 10 + "€𝄞").encode("utf-8")
    p.write_bytes(data)
    out, off = "", 0
    for _ in range(100):  # tiny chunks force boundaries mid-character
        r = read_log_chunk(p, off, limit=3)
        out += r["text"]
        if r["next_offset"] == off:
            break
        off = r["next_offset"]
    assert out == data.decode("utf-8")


def test_log_tail_and_cap(tmp_path):
    p = tmp_path / "big.log"
    p.write_bytes(b"x" * (300 * 1024) + "é".encode() * 10)
    r = read_log_chunk(p, None)
    assert r["truncated"] and len(r["text"].encode()) <= 256 * 1024
    assert r["next_offset"] == p.stat().st_size
    r = read_log_chunk(p, 0, limit=10**9)
    assert len(r["text"]) == 256 * 1024  # capped
    # A tail that would start inside a multibyte char skips to the next one.
    q = tmp_path / "t.log"
    q.write_bytes("€".encode() * 4)
    r = read_log_chunk(q, None, limit=4)
    assert r["text"] == "€" and r["offset"] == 9


def test_log_missing_file(tmp_path):
    assert read_log_chunk(tmp_path / "none.log", 0)["text"] == ""


# --------------------------------------------------------------- Windows path
# The POSIX tree-kill is covered above against real processes. On Linux the
# Windows branch can only be checked by substitution: assert it sends
# CTRL_BREAK_EVENT first and then escalates to a recursive taskkill, because
# Popen.terminate() alone does not end a child's own children on Windows.
class _FakeProc:
    def __init__(self, pid=4321, dies_on_signal=True):
        self.pid = pid
        self.signals = []
        self._dies = dies_on_signal
        self.waited = False

    def send_signal(self, sig):
        self.signals.append(sig)

    def wait(self, timeout=None):
        self.waited = True
        if self._dies:
            return 0
        raise subprocess.TimeoutExpired(cmd="x", timeout=timeout)


@pytest.fixture
def windows_mgr(tmp_path, monkeypatch):
    monkeypatch.setattr("mutadock.gui.jobs.IS_WINDOWS", True)
    monkeypatch.setattr(
        signal,
        "CTRL_BREAK_EVENT",
        getattr(signal, "CTRL_BREAK_EVENT", 1),
        raising=False,
    )
    m = JobManager(tmp_path / "state", cancel_timeout=0.1)
    yield m
    monkeypatch.setattr("mutadock.gui.jobs.IS_WINDOWS", False)
    m.shutdown()


def test_windows_cancel_escalates_to_taskkill_tree(windows_mgr, monkeypatch):
    calls = []
    monkeypatch.setattr(
        "mutadock.gui.jobs.subprocess.run",
        lambda cmd, **kw: calls.append(cmd) or subprocess.CompletedProcess(cmd, 0),
    )
    proc = _FakeProc(dies_on_signal=False)
    windows_mgr._terminate_tree(proc)
    assert proc.signals == [signal.CTRL_BREAK_EVENT]
    assert calls == [["taskkill", "/PID", "4321", "/T", "/F"]]


def test_windows_cancel_still_sweeps_the_tree_after_a_clean_exit(
    windows_mgr, monkeypatch
):
    """The parent exiting does not prove its children did."""
    calls = []
    monkeypatch.setattr(
        "mutadock.gui.jobs.subprocess.run",
        lambda cmd, **kw: calls.append(cmd) or subprocess.CompletedProcess(cmd, 0),
    )
    proc = _FakeProc(dies_on_signal=True)
    windows_mgr._terminate_tree(proc)
    assert proc.signals == [signal.CTRL_BREAK_EVENT] and len(calls) == 1
    assert "/T" in calls[0] and "/F" in calls[0]


def test_windows_cancel_survives_a_dead_process(windows_mgr, monkeypatch):
    monkeypatch.setattr(
        "mutadock.gui.jobs.subprocess.run",
        lambda cmd, **kw: subprocess.CompletedProcess(cmd, 128),
    )

    class Gone(_FakeProc):
        def send_signal(self, sig):
            raise OSError("process already exited")

    windows_mgr._terminate_tree(Gone())  # must not raise


def test_windows_launch_uses_a_new_process_group(windows_mgr, monkeypatch):
    captured = {}

    class DummyPopen:
        def __init__(self, argv, **kwargs):
            captured.update(kwargs)
            self.pid = 777

        def wait(self):
            return 0

    monkeypatch.setattr("mutadock.gui.jobs.subprocess.Popen", DummyPopen)
    monkeypatch.setattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0x200, raising=False)
    job = windows_mgr.submit(
        tool="fake", exec_argv=["x"], cwd=str(windows_mgr.state_dir), category="light"
    )
    assert captured.get("creationflags") == subprocess.CREATE_NEW_PROCESS_GROUP
    assert "start_new_session" not in captured
    assert job.pid == 777


def test_pid_alive_never_signals_on_windows(monkeypatch):
    """os.kill(pid, 0) would terminate the process on Windows — never use it."""
    import inspect

    import mutadock.gui.jobs as J

    src = inspect.getsource(J._pid_alive)
    windows_branch = src.split("if IS_WINDOWS:")[1].split("try:")[0]
    code = "\n".join(
        line.split("#")[0] for line in windows_branch.splitlines()
    )  # drop comments: one of them names os.kill as the thing to avoid
    assert "os.kill" not in code
    assert "OpenProcess" in code
