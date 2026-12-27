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
"""Filesystem access policy for ``md_gui``.

Every path that reaches the server — a directory listing, a tool's input or
output argument, a file to view — is canonicalised (symlinks followed) and must
fall under an explicitly allowed root. Relative paths are interpreted against
the GUI's working directory, never the server process's cwd. The GUI never
writes, renames or deletes files itself; outputs only ever come from the CLIs.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

__all__ = ["PathError", "PathPolicy", "is_windows_style"]

_WIN_DRIVE = re.compile(r"^[A-Za-z]:([\\/]|$)")


class PathError(ValueError):
    """A path was rejected; ``status`` is the HTTP code the server should use."""

    def __init__(self, message: str, status: int = 400) -> None:
        super().__init__(message)
        self.status = status


def is_windows_style(raw: str) -> bool:
    """True for ``C:\\...``, ``C:/...`` and UNC (``\\\\wsl$\\...``) paths."""
    return bool(_WIN_DRIVE.match(raw)) or raw.startswith("\\\\")


def _within(path: Path, root: Path) -> bool:
    return path == root or path.is_relative_to(root)


class PathPolicy:
    """Allow-list of roots.

    Args:
        workdir: Default working directory; relative paths resolve against it.
        extra_roots: Further directories the user deliberately allowed
            (``--allow-dir``). Tools may read inputs from and write outputs to
            these, like the workdir.
        readonly_roots: Directories that may be *viewed* but never handed to a
            tool (the GUI's own job-log directory).
    """

    def __init__(
        self,
        workdir: Path,
        extra_roots: list[Path] | tuple[Path, ...] = (),
        readonly_roots: list[Path] | tuple[Path, ...] = (),
    ) -> None:
        self.workdir = Path(workdir).resolve(strict=True)
        if not self.workdir.is_dir():
            raise PathError(f"Working directory is not a directory: {workdir}")
        self.tool_roots: list[Path] = [self.workdir]
        for r in extra_roots:
            rp = Path(r).resolve(strict=True)
            if not rp.is_dir():
                raise PathError(f"--allow-dir is not a directory: {r}")
            if rp not in self.tool_roots:
                self.tool_roots.append(rp)
        self.read_roots: list[Path] = list(self.tool_roots)
        for r in readonly_roots:
            rp = Path(r).resolve()
            if rp not in self.read_roots:
                self.read_roots.append(rp)

    # ------------------------------------------------------------------ helpers
    def _absolute(self, raw: str | os.PathLike, base: Path | None = None) -> Path:
        text = os.fspath(raw).strip()
        if not text:
            raise PathError("Empty path.")
        if "\x00" in text:
            raise PathError("Invalid path.")
        if os.name != "nt" and is_windows_style(text):
            raise PathError(
                f"'{text}' looks like a Windows path. The GUI backend runs on "
                "Linux/WSL: use the Linux form, e.g. /mnt/c/... ."
            )
        p = Path(text).expanduser()
        if not p.is_absolute():
            p = (base or self.workdir) / p
        return p

    def _check_roots(self, resolved: Path, roots: list[Path], shown: str) -> Path:
        if not any(_within(resolved, r) for r in roots):
            raise PathError(
                f"'{shown}' is outside the allowed directories. Start md_gui "
                "with --workdir or --allow-dir to permit it.",
                status=403,
            )
        return resolved

    # --------------------------------------------------------------- public API
    def resolve_existing(
        self,
        raw: str | os.PathLike,
        *,
        kind: str | None = None,
        for_tool: bool = False,
        base: Path | None = None,
    ) -> Path:
        """Canonicalise an existing path and check it against the roots.

        Args:
            kind: ``"file"`` or ``"dir"`` to require that type.
            for_tool: Check against tool roots (excludes read-only roots).
            base: Base for relative paths (default: the workdir).
        """
        p = self._absolute(raw, base)
        try:
            resolved = p.resolve(strict=True)
        except (FileNotFoundError, NotADirectoryError):
            raise PathError(f"Not found: {raw}", status=404) from None
        except (OSError, RuntimeError) as e:  # symlink loops, permissions
            raise PathError(f"Cannot access {raw}: {e}") from None
        self._check_roots(
            resolved, self.tool_roots if for_tool else self.read_roots, str(raw)
        )
        if kind == "file" and not resolved.is_file():
            raise PathError(f"Not a file: {raw}")
        if kind == "dir" and not resolved.is_dir():
            raise PathError(f"Not a directory: {raw}")
        return resolved

    def resolve_output(
        self, raw: str | os.PathLike, *, base: Path | None = None
    ) -> Path:
        """Canonicalise a path a tool will create (it may not exist yet).

        The nearest existing ancestor is resolved (following symlinks) and must
        lie within a tool root; the missing tail is re-attached unchanged.
        """
        p = self._absolute(raw, base)
        tail: list[str] = []
        cur = p
        while not cur.exists():
            if cur.name in ("..", "."):
                # Never let an unresolved '..' in the missing tail climb out.
                raise PathError(f"Invalid output path: {raw}")
            tail.append(cur.name)
            if cur.parent == cur:
                break
            cur = cur.parent
        try:
            anchor = cur.resolve(strict=True)
        except (OSError, RuntimeError) as e:
            raise PathError(f"Cannot access {raw}: {e}") from None
        resolved = anchor.joinpath(*reversed(tail)) if tail else anchor
        return self._check_roots(resolved, self.tool_roots, str(raw))

    def roots(self) -> list[dict]:
        """Roots for the UI (``writable`` false for view-only roots)."""
        return [{"path": str(r), "tool": r in self.tool_roots} for r in self.read_roots]

    def may_read(self, path: Path | str) -> bool:
        """True when *path*'s real target lies inside a readable root.

        Used to filter directory scans (symlinks inside a run folder can point
        anywhere), so a listing never exposes what a direct request would be
        refused.
        """
        try:
            target = Path(path).resolve(strict=True)
        except (OSError, RuntimeError):
            return False
        return any(_within(target, r) for r in self.read_roots)

    def list_dir(self, raw: str | None, *, show_hidden: bool = False) -> dict:
        """List a directory: folders first, then files, both name-sorted.

        Entries whose resolved target escapes the roots (outbound symlinks) are
        omitted rather than exposed.
        """
        d = self.resolve_existing(raw or self.workdir, kind="dir")
        entries = []
        try:
            it = list(os.scandir(d))
        except OSError as e:
            raise PathError(f"Cannot list {d}: {e}") from None
        for ent in it:
            if not show_hidden and ent.name.startswith("."):
                continue
            try:
                target = Path(ent.path).resolve(strict=True)
            except (OSError, RuntimeError):
                continue
            if not any(_within(target, r) for r in self.read_roots):
                continue
            try:
                is_dir = target.is_dir()
                st = target.stat()
            except OSError:
                continue
            entries.append(
                {
                    "name": ent.name,
                    "path": str(Path(ent.path)),
                    "dir": is_dir,
                    "size": None if is_dir else st.st_size,
                    "mtime": st.st_mtime,
                }
            )
        entries.sort(key=lambda e: (not e["dir"], str(e["name"]).lower()))
        parent = d.parent
        parent_ok = d != parent and any(_within(parent, r) for r in self.read_roots)
        return {
            "path": str(d),
            "parent": str(parent) if parent_ok else None,
            "entries": entries,
        }
