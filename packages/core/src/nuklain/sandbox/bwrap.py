"""Bubblewrap (bwrap) workspace sandbox and confined execution fallback for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import time
import tomllib
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from nuklain.identity import find_repo_root
from nuklain.journal.ledger import ChangeJournal
from nuklain.resources import get_bundled_data_root, resolve_config_file

SANDBOX_CONFIG_FILENAME = "sandbox.toml"

_SKIP_SNAPSHOT_DIRS = frozenset({".nuklain", ".git", "__pycache__", "Examples"})


class SandboxPolicy(BaseModel):
    """Execution isolation and path-protection policy loaded from `configs/sandbox.toml`."""

    model_config = ConfigDict(extra="forbid")

    bwrap_path: str = "/usr/bin/bwrap"
    allow_confined_fallback: bool = True
    unshare_net: bool = True
    unshare_pid: bool = True
    unshare_ipc: bool = True
    die_with_parent: bool = True
    clearenv: bool = True
    default_timeout_s: float = Field(default=30.0, gt=0.0, le=600.0)
    max_output_bytes: int = Field(default=262_144, ge=1024)
    allow_repo_reads: bool = True
    writable_subdirs: list[str] = Field(default_factory=lambda: ["."])
    readonly_binds: list[str] = Field(
        default_factory=lambda: [
            "/usr",
            "/bin",
            "/lib",
            "/lib64",
            "/etc/ssl",
            "/etc/ca-certificates",
        ]
    )
    blocked_paths: list[str] = Field(
        default_factory=lambda: [
            "Examples",
            ".git",
            "configs/llm_profiles.toml",
            "/etc/shadow",
            "/etc/passwd",
        ]
    )
    blocked_filenames: list[str] = Field(
        default_factory=lambda: [".env", "llm_profiles.toml", "id_rsa", "id_ed25519"]
    )
    allowed_env_vars: list[str] = Field(
        default_factory=lambda: [
            "PATH",
            "LANG",
            "LC_ALL",
            "TERM",
            "TMPDIR",
            "PYTHONNOUSERSITE",
        ]
    )
    allowed_executables: list[str] = Field(default_factory=list)


class SandboxRunResult(BaseModel):
    """Structured result of running a command inside `WorkspaceSandbox`."""

    argv: list[str]
    executed_argv: list[str]
    mode: Literal["bwrap", "confined_fallback"]
    bwrap_available: bool
    bwrap_reason: str = ""
    returncode: int
    stdout: str = ""
    stderr: str = ""
    timed_out: bool = False
    duration_ms: float = 0.0
    cwd: str = ""
    tx_id: str | None = None
    changed_files: list[str] = Field(default_factory=list)


def load_sandbox_policy(
    config_path: Path | str | None = None,
    *,
    config_dir: Path | str | None = None,
) -> SandboxPolicy:
    """Load `SandboxPolicy` from `configs/sandbox.toml`, falling back to schema defaults."""
    if config_path is not None:
        resolved = Path(config_path).resolve()
        if not resolved.is_file():
            raise FileNotFoundError(f"Sandbox config file not found: {resolved}")
        data = tomllib.loads(resolved.read_text(encoding="utf-8"))
        return SandboxPolicy.model_validate(data)

    if config_dir is not None:
        explicit = (Path(config_dir).resolve() / SANDBOX_CONFIG_FILENAME).resolve()
        if explicit.is_file():
            data = tomllib.loads(explicit.read_text(encoding="utf-8"))
            return SandboxPolicy.model_validate(data)

    resolved_cfg = resolve_config_file(f"configs/{SANDBOX_CONFIG_FILENAME}")
    if resolved_cfg is not None:
        data = tomllib.loads(resolved_cfg.read_text(encoding="utf-8"))
        return SandboxPolicy.model_validate(data)

    return SandboxPolicy()


def _is_within(path: Path, root: Path) -> bool:
    return path == root or root in path.parents


def _dedupe_paths(paths: Sequence[Path]) -> list[Path]:
    seen: set[Path] = set()
    ordered: list[Path] = []
    for item in paths:
        if item not in seen:
            seen.add(item)
            ordered.append(item)
    return ordered


def _decode_and_cap(data: bytes | str | None, max_bytes: int) -> str:
    if data is None:
        return ""
    if isinstance(data, str):
        raw = data.encode("utf-8", errors="replace")
    else:
        raw = data
    if len(raw) <= max_bytes:
        return raw.decode("utf-8", errors="replace")
    truncated = raw[:max_bytes].decode("utf-8", errors="replace")
    return f"{truncated}\n...[truncated {len(raw) - max_bytes} bytes]"


class WorkspaceSandbox:
    """Path-scoped, bwrap-backed execution sandbox with `ChangeJournal` file diff capture."""

    def __init__(
        self,
        workspace_root: Path | str = ".",
        *,
        policy: SandboxPolicy | None = None,
        repo_root: Path | str | None = None,
        extra_read_roots: Sequence[Path | str] | None = None,
        extra_write_roots: Sequence[Path | str] | None = None,
    ) -> None:
        self.workspace_root: Path = Path(workspace_root).resolve()
        self.policy: SandboxPolicy = policy or load_sandbox_policy()

        if repo_root is not None:
            self.repo_root: Path | None = Path(repo_root).resolve()
        else:
            detected = find_repo_root(self.workspace_root) or find_repo_root()
            self.repo_root = detected.resolve() if detected is not None else None

        writable_candidates: list[Path] = []
        for subdir in self.policy.writable_subdirs:
            candidate = (self.workspace_root / subdir).resolve()
            if not _is_within(candidate, self.workspace_root):
                raise PermissionError(
                    f"Configured writable_subdir escapes workspace_root: {subdir!r}"
                )
            writable_candidates.append(candidate)
        for extra in extra_write_roots or ():
            writable_candidates.append(Path(extra).resolve())
        self._writable_roots: list[Path] = _dedupe_paths(writable_candidates)

        readable_candidates: list[Path] = [*self._writable_roots, self.workspace_root]
        if self.policy.allow_repo_reads:
            if self.repo_root is not None:
                readable_candidates.append(self.repo_root)
            else:
                data_root = get_bundled_data_root()
                if data_root is not None:
                    readable_candidates.append(data_root)
        for extra in extra_read_roots or ():
            readable_candidates.append(Path(extra).resolve())
        self._readable_roots: list[Path] = _dedupe_paths(readable_candidates)

    @property
    def writable_roots(self) -> tuple[Path, ...]:
        """Return resolved writable root directories."""
        return tuple(self._writable_roots)

    @property
    def readable_roots(self) -> tuple[Path, ...]:
        """Return resolved readable root directories."""
        return tuple(self._readable_roots)

    def _is_blocked_path(self, candidate: Path) -> str | None:
        if candidate.name in self.policy.blocked_filenames:
            return f"Blocked protected filename: {candidate.name}"

        for entry in self.policy.blocked_paths:
            entry_path = Path(entry)
            if entry_path.is_absolute():
                blocked_norm = Path(os.path.normpath(str(entry_path)))
                blocked_res = entry_path.resolve(strict=False)
                if _is_within(candidate, blocked_norm) or _is_within(candidate, blocked_res):
                    return f"Blocked protected path: {entry}"
                continue

            for base in (self.workspace_root, self.repo_root):
                if base is None:
                    continue
                base_norm = Path(os.path.normpath(str(base / entry_path)))
                base_res = (base / entry_path).resolve(strict=False)
                if _is_within(candidate, base_norm) or _is_within(candidate, base_res):
                    return f"Blocked protected path: {entry}"

            entry_parts = entry_path.parts
            cand_parts = candidate.parts
            if len(entry_parts) == 1:
                if entry_parts[0] in cand_parts:
                    return f"Blocked protected path segment: {entry}"
            elif len(cand_parts) >= len(entry_parts):
                n = len(entry_parts)
                for idx in range(len(cand_parts) - n + 1):
                    if cand_parts[idx : idx + n] == entry_parts:
                        return f"Blocked protected path: {entry}"

        return None

    def _normalize_and_check_common(self, path: Path | str) -> tuple[Path, Path]:
        raw_str = str(path)
        if not raw_str.strip() or "\x00" in raw_str:
            raise PermissionError("Empty or null-byte path is forbidden.")

        raw_path = Path(raw_str)
        raw_candidate = raw_path if raw_path.is_absolute() else (self.workspace_root / raw_path)
        logical = Path(os.path.normpath(str(raw_candidate)))
        resolved = raw_candidate.resolve(strict=False)

        if not raw_path.is_absolute() and not _is_within(logical, self.workspace_root):
            raise PermissionError(
                f"Relative path traversal ('..') escapes workspace root: {raw_str!r}"
            )

        for candidate in (logical, resolved):
            reason = self._is_blocked_path(candidate)
            if reason is not None:
                raise PermissionError(f"{reason}: {raw_str!r}")

        return logical, resolved

    def validate_write_path(self, path: Path | str) -> Path:
        """Validate that `path` lies inside writable workspace roots and is not protected."""
        logical, resolved = self._normalize_and_check_common(path)
        if not any(_is_within(logical, root) for root in self._writable_roots):
            raise PermissionError(f"Write target outside writable workspace roots: {path!r}")
        if not any(_is_within(resolved, root) for root in self._writable_roots):
            raise PermissionError(
                f"Write target resolves via symlink outside writable workspace roots: {path!r}"
            )
        return resolved

    def validate_read_path(self, path: Path | str) -> Path:
        """Validate that `path` lies inside readable roots and is not protected."""
        logical, resolved = self._normalize_and_check_common(path)
        if not any(_is_within(logical, root) for root in self._readable_roots):
            raise PermissionError(f"Read target outside allowed roots: {path!r}")
        if not any(_is_within(resolved, root) for root in self._readable_roots):
            raise PermissionError(
                f"Read target resolves via symlink outside allowed roots: {path!r}"
            )
        return resolved

    def _resolve_bwrap_binary(self) -> str | None:
        configured = self.policy.bwrap_path
        cand = Path(configured)
        if cand.is_file() and os.access(cand, os.X_OK):
            return str(cand)
        found = shutil.which(configured)
        return found

    def probe_bwrap(self) -> tuple[bool, str]:
        """Probe whether `bwrap` can create namespaces in the current runtime environment."""
        bwrap_bin = self._resolve_bwrap_binary()
        if bwrap_bin is None:
            return False, f"bwrap binary not found or not executable: {self.policy.bwrap_path}"

        probe_cmd = [
            bwrap_bin,
            "--ro-bind",
            "/",
            "/",
            "--proc",
            "/proc",
            "--dev",
            "/dev",
            "--",
            sys.executable,
            "-c",
            "pass",
        ]
        try:
            proc = subprocess.run(
                probe_cmd,
                capture_output=True,
                text=True,
                timeout=5.0,
                check=False,
            )
        except OSError as exc:
            return False, str(exc)
        except subprocess.TimeoutExpired:
            return False, "bwrap probe timed out"

        if proc.returncode == 0:
            return True, "ok"
        detail = (proc.stderr or proc.stdout).strip() or f"bwrap exited with {proc.returncode}"
        return False, detail

    def _build_sanitized_env(self, extra_env: Mapping[str, str] | None = None) -> dict[str, str]:
        clean: dict[str, str] = {}
        for var in self.policy.allowed_env_vars:
            val = os.environ.get(var)
            if val is not None:
                clean[var] = val
        clean.setdefault("PATH", "/usr/local/bin:/usr/bin:/bin")
        if extra_env is not None:
            for key, val in extra_env.items():
                clean[str(key)] = str(val)
        return clean

    def _protected_mount_targets(self) -> list[Path]:
        targets: list[Path] = []
        for entry in self.policy.blocked_paths:
            entry_path = Path(entry)
            if entry_path.is_absolute():
                targets.append(Path(os.path.normpath(str(entry_path))))
                targets.append(entry_path.resolve(strict=False))
                continue
            for base in (self.workspace_root, self.repo_root):
                if base is None:
                    continue
                targets.append(Path(os.path.normpath(str(base / entry_path))))
                targets.append((base / entry_path).resolve(strict=False))
        return _dedupe_paths([p for p in targets if p.exists()])

    def build_bwrap_command(
        self,
        argv: Sequence[str],
        *,
        writable_paths: Sequence[Path | str] | None = None,
        net_unshare: bool | None = None,
        cwd: Path | str | None = None,
        env: Mapping[str, str] | None = None,
    ) -> list[str]:
        """Construct the `bwrap` command line isolating `argv` with protected-path masks."""
        argv_list = [str(part) for part in argv]
        if not argv_list:
            raise ValueError("argv must not be empty")

        bwrap_bin = self._resolve_bwrap_binary() or self.policy.bwrap_path
        cmd: list[str] = [
            bwrap_bin,
            "--ro-bind",
            "/",
            "/",
            "--dev",
            "/dev",
            "--proc",
            "/proc",
            "--tmpfs",
            "/tmp",
        ]

        use_net_unshare = self.policy.unshare_net if net_unshare is None else net_unshare
        if use_net_unshare:
            cmd.append("--unshare-net")
        if self.policy.unshare_pid:
            cmd.append("--unshare-pid")
        if self.policy.unshare_ipc:
            cmd.append("--unshare-ipc")
        if self.policy.die_with_parent:
            cmd.append("--die-with-parent")
        if self.policy.clearenv:
            cmd.append("--clearenv")
            sanitized_env = self._build_sanitized_env(env)
            for key in sorted(sanitized_env):
                cmd.extend(["--setenv", key, sanitized_env[key]])

        resolved_writes = (
            [self.validate_write_path(p) for p in writable_paths]
            if writable_paths is not None
            else list(self._writable_roots)
        )
        for wp in _dedupe_paths(resolved_writes):
            cmd.extend(["--bind", str(wp), str(wp)])

        # Apply protected-path masks AFTER writable binds so secrets remain hidden.
        for protected in self._protected_mount_targets():
            if protected.is_dir():
                cmd.extend(["--tmpfs", str(protected)])
            elif protected.is_file():
                cmd.extend(["--ro-bind", "/dev/null", str(protected)])

        target_cwd = self.workspace_root if cwd is None else self.validate_write_path(cwd)
        cmd.extend(["--chdir", str(target_cwd)])
        cmd.append("--")
        cmd.extend(argv_list)
        return cmd

    def read_text_scoped(self, path: Path | str) -> str:
        """Read UTF-8 text from `path` only after passing sandbox read validation."""
        target = self.validate_read_path(path)
        return target.read_text(encoding="utf-8")

    def write_text_scoped(
        self,
        path: Path | str,
        content: str,
        *,
        journal: ChangeJournal | None = None,
        tx_id: str | None = None,
        actor: str = "fred",
        summary: str | None = None,
    ) -> tuple[Path, str | None]:
        """Write UTF-8 text inside writable workspace roots and optionally record in `ChangeJournal`."""
        target = self.validate_write_path(path)
        before_bytes = target.read_bytes() if target.is_file() else None
        after_bytes = content.encode("utf-8")

        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(after_bytes)

        if journal is None:
            return target, None

        if tx_id is not None:
            journal.record_file_change(
                tx_id,
                target,
                before_bytes,
                after_bytes,
                kind="file_write",
            )
            return target, tx_id

        with journal.transaction(
            actor=actor,
            summary=summary or f"Write {target.name}",
            metadata={"path": self._rel_to_workspace(target)},
        ) as created_tx:
            journal.record_file_change(
                created_tx,
                target,
                before_bytes,
                after_bytes,
                kind="file_write",
            )
        return target, created_tx

    def _rel_to_workspace(self, path: Path) -> str:
        try:
            return path.relative_to(self.workspace_root).as_posix()
        except ValueError:
            return str(path)

    def _snapshot_writable_tree(self) -> dict[Path, bytes]:
        snapshot: dict[Path, bytes] = {}
        for root in self._writable_roots:
            if not root.is_dir():
                continue
            for dirpath, dirnames, filenames in os.walk(root, followlinks=False):
                dirnames[:] = sorted(
                    d for d in dirnames if d not in _SKIP_SNAPSHOT_DIRS
                )
                base = Path(dirpath)
                for fname in sorted(filenames):
                    if fname in self.policy.blocked_filenames:
                        continue
                    fpath = base / fname
                    if fpath.is_symlink() or not fpath.is_file():
                        continue
                    resolved = fpath.resolve()
                    if self._is_blocked_path(resolved) is not None:
                        continue
                    snapshot[resolved] = resolved.read_bytes()
        return snapshot

    def _validate_command_argv(self, argv_list: list[str]) -> None:
        if not argv_list:
            raise ValueError("argv must not be empty")
        exe_name = Path(argv_list[0]).name
        if self.policy.allowed_executables:
            if (
                argv_list[0] not in self.policy.allowed_executables
                and exe_name not in self.policy.allowed_executables
            ):
                raise PermissionError(
                    f"Executable {argv_list[0]!r} is not in policy.allowed_executables."
                )

        # Defense-in-depth for confined fallback: reject explicit path arguments targeting protected paths.
        for token in argv_list[1:]:
            if not token:
                continue
            if token in ("Examples", ".git"):
                raise PermissionError(f"Command argument references protected path: {token!r}")
            if not token.startswith("-") and " " not in token and (
                "/" in token or token.startswith("..")
            ):
                raw_path = Path(token)
                candidate = raw_path if raw_path.is_absolute() else (self.workspace_root / raw_path)
                for check in (
                    Path(os.path.normpath(str(candidate))),
                    candidate.resolve(strict=False),
                ):
                    reason = self._is_blocked_path(check)
                    if reason is not None:
                        raise PermissionError(f"{reason}: {token!r}")

    def run_command(
        self,
        argv: Sequence[str],
        *,
        cwd: Path | str | None = None,
        timeout_s: float | None = None,
        env: dict[str, str] | None = None,
        journal: ChangeJournal | None = None,
        actor: str = "fred",
        force_fallback: bool = False,
    ) -> SandboxRunResult:
        """Execute `argv` inside `bwrap` (or confined fallback) and journal file changes."""
        argv_list = [str(part) for part in argv]
        self._validate_command_argv(argv_list)

        resolved_cwd = (
            self.workspace_root if cwd is None else self.validate_write_path(cwd)
        )
        if not resolved_cwd.is_dir():
            raise FileNotFoundError(f"Sandbox cwd does not exist: {resolved_cwd}")

        effective_timeout = (
            self.policy.default_timeout_s if timeout_s is None else float(timeout_s)
        )
        clean_env = self._build_sanitized_env(env)

        bwrap_ok, bwrap_reason = self.probe_bwrap()
        use_fallback = force_fallback or not bwrap_ok
        if use_fallback:
            if not force_fallback and not self.policy.allow_confined_fallback:
                raise RuntimeError(
                    f"bwrap sandbox unavailable and allow_confined_fallback=false: {bwrap_reason}"
                )
            mode: Literal["bwrap", "confined_fallback"] = "confined_fallback"
            exec_argv = list(argv_list)
            reason = (
                f"forced confined fallback ({bwrap_reason})"
                if force_fallback
                else bwrap_reason
            )
        else:
            mode = "bwrap"
            exec_argv = self.build_bwrap_command(
                argv_list,
                cwd=resolved_cwd,
                env=env,
            )
            reason = bwrap_reason

        before_tree = self._snapshot_writable_tree() if journal is not None else {}

        t0 = time.perf_counter()
        timed_out = False
        returncode = 0
        raw_stdout: bytes | str | None = b""
        raw_stderr: bytes | str | None = b""

        try:
            proc = subprocess.run(
                exec_argv,
                cwd=str(resolved_cwd),
                env=clean_env,
                capture_output=True,
                timeout=effective_timeout,
                check=False,
            )
            returncode = proc.returncode
            raw_stdout = proc.stdout
            raw_stderr = proc.stderr
        except subprocess.TimeoutExpired as exc:
            timed_out = True
            returncode = -1
            raw_stdout = exc.stdout
            raw_stderr = exc.stderr

        duration_ms = round((time.perf_counter() - t0) * 1000.0, 3)
        stdout = _decode_and_cap(raw_stdout, self.policy.max_output_bytes)
        stderr = _decode_and_cap(raw_stderr, self.policy.max_output_bytes)

        tx_id: str | None = None
        changed_files: list[str] = []
        if journal is not None:
            after_tree = self._snapshot_writable_tree()
            created = sorted(p for p in after_tree if p not in before_tree)
            modified = sorted(
                p for p in after_tree if p in before_tree and after_tree[p] != before_tree[p]
            )
            deleted = sorted(p for p in before_tree if p not in after_tree)
            all_changed = [*created, *modified, *deleted]
            if all_changed:
                summary_cmd = " ".join(argv_list[:4])
                with journal.transaction(
                    actor=actor,
                    summary=f"Sandbox command: {summary_cmd}",
                    metadata={
                        "argv": argv_list,
                        "mode": mode,
                        "returncode": returncode,
                        "timed_out": timed_out,
                    },
                ) as open_tx:
                    for path in created:
                        journal.record_file_change(
                            open_tx, path, None, after_tree[path], kind="file_write"
                        )
                    for path in modified:
                        journal.record_file_change(
                            open_tx,
                            path,
                            before_tree[path],
                            after_tree[path],
                            kind="file_write",
                        )
                    for path in deleted:
                        journal.record_file_change(
                            open_tx, path, before_tree[path], None, kind="file_delete"
                        )
                tx_id = open_tx
                changed_files = sorted(self._rel_to_workspace(p) for p in all_changed)

        return SandboxRunResult(
            argv=argv_list,
            executed_argv=exec_argv,
            mode=mode,
            bwrap_available=bwrap_ok,
            bwrap_reason=reason,
            returncode=returncode,
            stdout=stdout,
            stderr=stderr,
            timed_out=timed_out,
            duration_ms=duration_ms,
            cwd=str(resolved_cwd),
            tx_id=tx_id,
            changed_files=changed_files,
        )


__all__ = [
    "SANDBOX_CONFIG_FILENAME",
    "SandboxPolicy",
    "SandboxRunResult",
    "WorkspaceSandbox",
    "load_sandbox_policy",
]
