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
"""Subprocess job manager for ``md_gui``.

Lifecycle::

    queued -> running -> completed | failed
                      -> cancelling -> cancelled
    queued -> cancelled
    (any non-terminal job found at start-up) -> interrupted

* **Concurrency** — ``compute`` jobs share a FIFO queue capped at
  ``max_jobs`` (default 1); ``light`` jobs (reports, CSV utilities) start
  immediately. Two non-terminal jobs may not target the same output path.
* **Cancellation kills the whole process tree** — POSIX: the child runs in its
  own session, so SIGTERM then SIGKILL go to its process group. Windows: the
  child gets its own process group; CTRL_BREAK_EVENT first, then
  ``taskkill /T /F``.
* **Shutdown** — :meth:`JobManager.shutdown` cancels running jobs and drops
  queued ones, recording final statuses. After a crash, leftover non-terminal
  jobs are marked ``interrupted`` (their processes may still be running; the
  GUI does not reattach).
* **State** — one RLock guards everything; ``jobs.json`` is written atomically
  (temp file + ``os.replace``); a lock file stops two servers sharing a state
  directory.
"""

from __future__ import annotations

import json
import os
import signal
import subprocess
import threading
import time
import uuid
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

__all__ = [
    "Job",
    "JobManager",
    "JobError",
    "StateLocked",
    "TERMINAL",
    "read_log_chunk",
]

TERMINAL = frozenset({"completed", "failed", "cancelled", "interrupted"})
ACTIVE = frozenset({"queued", "running", "cancelling"})
LOG_CHUNK = 256 * 1024
MAX_HISTORY = 200
IS_WINDOWS = os.name == "nt"


class JobError(Exception):
    """A job request was rejected (``status`` = HTTP code)."""

    def __init__(self, message: str, status: int = 400) -> None:
        super().__init__(message)
        self.status = status


class StateLocked(RuntimeError):
    """Another md_gui server owns the state directory."""


@dataclass
class Job:
    id: str
    tool: str
    args: list[str]
    exec_argv: list[str]
    display: str
    cwd: str
    category: str = "compute"
    output: str | None = None
    results_dir: str | None = None
    values: dict = field(default_factory=dict)
    status: str = "queued"
    pid: int | None = None
    returncode: int | None = None
    created: float = field(default_factory=time.time)
    started: float | None = None
    ended: float | None = None
    note: str | None = None

    def public(self) -> dict:
        d = asdict(self)
        d.pop("exec_argv")
        return d


# ------------------------------------------------------------------ helpers
def _pid_alive(pid: int) -> bool:
    if pid <= 0:
        return False
    if IS_WINDOWS:  # os.kill(pid, 0) would TerminateProcess on Windows!
        import ctypes

        kernel32 = ctypes.windll.kernel32  # type: ignore[attr-defined]
        handle = kernel32.OpenProcess(0x1000, False, pid)  # QUERY_LIMITED_INFO
        if not handle:
            return False
        code = ctypes.c_ulong()
        kernel32.GetExitCodeProcess(handle, ctypes.byref(code))
        kernel32.CloseHandle(handle)
        return code.value == 259  # STILL_ACTIVE
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def _utf8_safe_end(chunk: bytes) -> int:
    """Length of *chunk* excluding a trailing, incomplete UTF-8 sequence."""
    n = len(chunk)
    for i in range(1, min(4, n) + 1):
        b = chunk[n - i]
        if b & 0xC0 == 0x80:  # continuation byte: keep looking for the lead
            continue
        if b >= 0xC0:
            need = 2 if b < 0xE0 else 3 if b < 0xF0 else 4
            return n - i if need > i else n
        return n  # ASCII lead: nothing incomplete
    return n


def read_log_chunk(
    path: Path, offset: int | None, limit: int = LOG_CHUNK
) -> dict[str, Any]:
    """Read up to *limit* bytes of a log from byte *offset*.

    ``offset=None`` returns the tail (last *limit* bytes). Chunks never end in
    the middle of a UTF-8 character, and a tail never starts in one, so
    ``next_offset`` can be fed straight back.
    """
    limit = max(4, min(int(limit), LOG_CHUNK))  # >= one UTF-8 character
    try:
        size = path.stat().st_size
    except FileNotFoundError:
        return {
            "text": "",
            "offset": 0,
            "next_offset": 0,
            "size": 0,
            "truncated": False,
        }
    truncated = False
    if offset is None:
        offset = max(0, size - limit)
        truncated = offset > 0
    offset = max(0, min(int(offset), size))
    with open(path, "rb") as fh:
        fh.seek(offset)
        chunk = fh.read(limit)
    if truncated:
        skip = 0
        while skip < len(chunk) and skip < 3 and chunk[skip] & 0xC0 == 0x80:
            skip += 1
        chunk = chunk[skip:]
        offset += skip
    end = _utf8_safe_end(chunk)
    chunk = chunk[:end]
    return {
        "text": chunk.decode("utf-8", errors="replace"),
        "offset": offset,
        "next_offset": offset + len(chunk),
        "size": size,
        "truncated": truncated,
    }


# -------------------------------------------------------------------- manager
class JobManager:
    """Owns the job queue, child processes and persisted history."""

    def __init__(
        self,
        state_dir: Path,
        *,
        max_jobs: int = 1,
        cancel_timeout: float = 10.0,
        max_history: int = MAX_HISTORY,
    ) -> None:
        self.state_dir = Path(state_dir)
        self.logs_dir = self.state_dir / "jobs"
        self.logs_dir.mkdir(parents=True, exist_ok=True)
        self.max_jobs = max(1, int(max_jobs))
        self.cancel_timeout = cancel_timeout
        self.max_history = max_history
        self._lock = threading.RLock()
        self._jobs: dict[str, Job] = {}
        self._procs: dict[str, subprocess.Popen] = {}
        self._closed = False
        self._lock_path = self.state_dir / "server.lock"
        self._acquire_state_lock()
        try:
            self._load()
        except Exception:
            self._release_state_lock()
            raise

    # ------------------------------------------------------------- state lock
    def _acquire_state_lock(self) -> None:
        for _ in range(2):
            try:
                fd = os.open(self._lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            except FileExistsError:
                try:
                    pid = int(self._lock_path.read_text().strip() or 0)
                except (OSError, ValueError):
                    pid = 0
                if pid and pid != os.getpid() and _pid_alive(pid):
                    raise StateLocked(
                        f"Another md_gui (PID {pid}) is using {self.state_dir}. "
                        "Stop it, or start this one with --state-dir DIR."
                    ) from None
                try:
                    self._lock_path.unlink()  # stale lock
                except FileNotFoundError:
                    pass
                continue
            with os.fdopen(fd, "w") as fh:
                fh.write(str(os.getpid()))
            return
        raise StateLocked(f"Could not lock {self.state_dir}")

    def _release_state_lock(self) -> None:
        try:
            if self._lock_path.read_text().strip() == str(os.getpid()):
                self._lock_path.unlink()
        except (OSError, ValueError):
            pass

    # ------------------------------------------------------------- persistence
    @property
    def _db(self) -> Path:
        return self.state_dir / "jobs.json"

    def _load(self) -> None:
        if not self._db.exists():
            return
        try:
            raw = json.loads(self._db.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            backup = self._db.with_suffix(f".corrupt-{int(time.time())}.json")
            os.replace(self._db, backup)
            return
        known = set(Job.__dataclass_fields__)
        changed = False
        for item in raw.get("jobs", []):
            job = Job(**{k: v for k, v in item.items() if k in known})
            if job.status in ACTIVE:
                job.note = f"md_gui stopped while this job was {job.status}; " + (
                    f"its process (PID {job.pid}) may still be running."
                    if job.pid
                    else "it never started."
                )
                job.status = "interrupted"
                job.ended = job.ended or time.time()
                changed = True
            self._jobs[job.id] = job
        if changed:
            self._save()

    def _save(self) -> None:
        with self._lock:
            data = {"version": 1, "jobs": [asdict(j) for j in self._jobs.values()]}
            tmp = self._db.with_name(f"jobs.{os.getpid()}.{uuid.uuid4().hex}.tmp")
            tmp.write_text(json.dumps(data, indent=1), encoding="utf-8")
            os.replace(tmp, self._db)

    def _prune(self) -> None:
        done = [j for j in self._jobs.values() if j.status in TERMINAL]
        excess = len(self._jobs) - self.max_history
        if excess <= 0:
            return
        for job in sorted(done, key=lambda j: j.created)[:excess]:
            self._jobs.pop(job.id, None)
            try:
                self.log_path(job.id).unlink()
            except OSError:
                pass

    # ------------------------------------------------------------------ query
    def log_path(self, job_id: str) -> Path:
        if not job_id.isalnum():
            raise JobError("Bad job id", 404)
        return self.logs_dir / f"{job_id}.log"

    def get(self, job_id: str) -> Job:
        with self._lock:
            job = self._jobs.get(job_id)
            if job is None:
                raise JobError(f"No such job: {job_id}", 404)
            return job

    def list_jobs(self) -> list[dict]:
        with self._lock:
            jobs = sorted(self._jobs.values(), key=lambda j: j.created, reverse=True)
            out = []
            queued = [j.id for j in self._queue()]
            for j in jobs:
                d = j.public()
                d["queue_position"] = queued.index(j.id) + 1 if j.id in queued else None
                out.append(d)
            return out

    def read_log(self, job_id: str, offset: int | None, limit: int = LOG_CHUNK):
        job = self.get(job_id)
        res = read_log_chunk(self.log_path(job_id), offset, limit)
        res["status"] = job.status
        return res

    def writes_to(self, directory: Path | str) -> bool:
        """True when a non-terminal job is writing into *directory*."""
        target = str(Path(directory))
        with self._lock:
            for job in self._jobs.values():
                if job.status not in ACTIVE:
                    continue
                for out in (job.results_dir, job.output):
                    if not out:
                        continue
                    if out == target or out.startswith(target.rstrip("/") + "/"):
                        return True
        return False

    def _queue(self) -> list[Job]:
        return sorted(
            (j for j in self._jobs.values() if j.status == "queued"),
            key=lambda j: j.created,
        )

    # ----------------------------------------------------------------- submit
    def submit(
        self,
        *,
        tool: str,
        exec_argv: list[str],
        args: list[str] | None = None,
        display: str = "",
        cwd: str,
        category: str = "compute",
        output: str | None = None,
        results_dir: str | None = None,
        values: dict | None = None,
    ) -> Job:
        """Queue (compute) or start (light) a job. Raises :class:`JobError`."""
        with self._lock:
            if self._closed:
                raise JobError("Server is shutting down.", 503)
            if output:
                for other in self._jobs.values():
                    if other.status in ACTIVE and other.output == output:
                        raise JobError(
                            f"Job {other.id[:8]} ({other.tool}, {other.status}) "
                            f"already writes to {output}. Wait for it, cancel it, "
                            "or choose another output location.",
                            409,
                        )
            job = Job(
                id=uuid.uuid4().hex,
                tool=tool,
                args=list(args or []),
                exec_argv=list(exec_argv),
                display=display,
                cwd=cwd,
                category=category,
                output=output,
                results_dir=results_dir,
                values=dict(values or {}),
            )
            self._jobs[job.id] = job
            if category == "light":
                self._start(job)
            else:
                self._pump()
            self._prune()
            self._save()
            return job

    def _running_compute(self) -> int:
        return sum(
            1
            for j in self._jobs.values()
            if j.category != "light" and j.status in ("running", "cancelling")
        )

    def _pump(self) -> None:
        """Start queued compute jobs while below the concurrency cap."""
        while not self._closed and self._running_compute() < self.max_jobs:
            queue = self._queue()
            if not queue:
                return
            self._start(queue[0])

    def _start(self, job: Job) -> None:
        log_path = self.log_path(job.id)
        env = dict(os.environ, PYTHONUNBUFFERED="1", PYTHONIOENCODING="utf-8")
        kwargs: dict[str, Any] = {}
        if IS_WINDOWS:
            # Absent from subprocess on POSIX, so look it up defensively.
            kwargs["creationflags"] = getattr(
                subprocess, "CREATE_NEW_PROCESS_GROUP", 0x00000200
            )
        else:
            kwargs["start_new_session"] = True
        log = open(log_path, "ab")
        try:
            log.write(
                (
                    f"$ {job.display or ' '.join(job.args)}\n"
                    f"# cwd: {job.cwd}\n"
                    f"# started: {time.strftime('%Y-%m-%d %H:%M:%S')}\n\n"
                ).encode()
            )
            log.flush()
            proc = subprocess.Popen(
                job.exec_argv,
                cwd=job.cwd,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=subprocess.STDOUT,
                env=env,
                **kwargs,
            )
        except OSError as e:
            log.write(f"\n[md_gui] failed to start: {e}\n".encode())
            log.close()
            job.status = "failed"
            job.note = f"Failed to start: {e}"
            job.ended = time.time()
            return
        job.status = "running"
        job.pid = proc.pid
        job.started = time.time()
        self._procs[job.id] = proc
        threading.Thread(
            target=self._wait,
            args=(job, proc, log),
            daemon=True,
            name=f"job-{job.id[:8]}",
        ).start()

    def _wait(self, job: Job, proc: subprocess.Popen, log) -> None:
        rc = proc.wait()
        with self._lock:
            try:
                log.write(f"\n[md_gui] exited with code {rc}\n".encode())
            finally:
                log.close()
            job.returncode = rc
            job.ended = time.time()
            if job.status == "cancelling":
                job.status = "cancelled"
            else:
                job.status = "completed" if rc == 0 else "failed"
            self._procs.pop(job.id, None)
            self._pump()
            self._save()

    # ----------------------------------------------------------------- cancel
    def cancel(self, job_id: str, *, wait: bool = False) -> Job:
        """Cancel a job; for a running one, terminate its whole process tree."""
        with self._lock:
            job = self.get(job_id)
            if job.status == "queued":
                job.status = "cancelled"
                job.ended = time.time()
                self._save()
                return job
            if job.status != "running":
                return job  # already terminal or cancelling
            job.status = "cancelling"
            proc = self._procs.get(job_id)
            self._save()
        if proc is not None:
            t = threading.Thread(target=self._terminate_tree, args=(proc,), daemon=True)
            t.start()
            if wait:
                t.join()
                proc.wait()
        return job

    def _terminate_tree(self, proc: subprocess.Popen) -> None:
        if IS_WINDOWS:
            try:
                proc.send_signal(signal.CTRL_BREAK_EVENT)  # type: ignore[attr-defined]
            except OSError:
                pass
            try:
                proc.wait(timeout=self.cancel_timeout)
            except subprocess.TimeoutExpired:
                pass
            # Kill whatever remains of the tree (no-op if already gone).
            subprocess.run(
                ["taskkill", "/PID", str(proc.pid), "/T", "/F"],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                check=False,
            )
            return
        pgid = proc.pid  # start_new_session => the child leads its own group
        try:
            os.killpg(pgid, signal.SIGTERM)
        except ProcessLookupError:
            return
        try:
            proc.wait(timeout=self.cancel_timeout)
        except subprocess.TimeoutExpired:
            pass
        # Grandchildren may ignore SIGTERM or outlive the parent: kill the group.
        deadline = time.time() + self.cancel_timeout
        while True:
            try:
                os.killpg(pgid, signal.SIGKILL)
            except ProcessLookupError:
                break
            if time.time() > deadline:
                break
            time.sleep(0.1)

    # --------------------------------------------------------------- shutdown
    def shutdown(self) -> None:
        """Cancel running jobs, drop queued ones, persist, release the lock."""
        with self._lock:
            if self._closed:
                return
            self._closed = True
            for job in self._queue():
                job.status = "cancelled"
                job.note = "Dropped from the queue when md_gui stopped."
                job.ended = time.time()
            running = [j.id for j in self._jobs.values() if j.status == "running"]
            self._save()
        threads = []
        for jid in running:
            t = threading.Thread(target=self.cancel, args=(jid,), kwargs={"wait": True})
            t.start()
            threads.append(t)
        for t in threads:
            t.join()
        # Waiter threads record final statuses; give them a moment to finish.
        deadline = time.time() + 5
        while time.time() < deadline:
            with self._lock:
                if not any(j.status in ACTIVE for j in self._jobs.values()):
                    break
            time.sleep(0.05)
        with self._lock:
            for j in self._jobs.values():
                if j.status in ACTIVE:
                    j.status = "interrupted"
                    j.note = "md_gui stopped before this job's final status was known."
            self._save()
        self._release_state_lock()
