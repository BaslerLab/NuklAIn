"""Localhost dynamic port binding and workspace daemon probing helpers.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import socket
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any


def probe_workspace_daemon(
    workspace_root: Path,
    *,
    timeout_s: float = 0.5,
) -> dict[str, Any] | None:
    """Return `.nuklain/daemon.json` metadata when a healthy matching workspace daemon is live."""
    ws = workspace_root.resolve()
    session_file = ws / ".nuklain" / "daemon.json"
    if not session_file.is_file():
        return None
    try:
        data = json.loads(session_file.read_text(encoding="utf-8"))
    except Exception:
        return None
    if not isinstance(data, dict):
        return None

    recorded_ws = data.get("workspace_root")
    if isinstance(recorded_ws, str) and recorded_ws.strip():
        try:
            if Path(recorded_ws).resolve() != ws:
                return None
        except OSError:
            return None

    url = str(data.get("url") or "").strip().rstrip("/")
    if not url or not (url.startswith("http://") or url.startswith("https://")):
        return None

    health_url = f"{url}/api/health"
    try:
        req = urllib.request.Request(health_url, method="GET")
        opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
        with opener.open(req, timeout=timeout_s) as resp:
            if resp.status != 200:
                return None
            payload = json.loads(resp.read().decode("utf-8"))
            if not isinstance(payload, dict) or payload.get("status") != "ok":
                return None
            health_ws = payload.get("workspace_root")
            if isinstance(health_ws, str) and health_ws.strip():
                if Path(health_ws).resolve() != ws:
                    return None
    except Exception:
        return None
    return data


def _try_bind_socket(host: str, port: int) -> socket.socket | None:
    infos = socket.getaddrinfo(host, port, type=socket.SOCK_STREAM)
    last_sock: socket.socket | None = None
    for family, socktype, proto, _canon, sockaddr in infos:
        sock: socket.socket | None = None
        try:
            sock = socket.socket(family, socktype, proto)
            sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
            sock.bind(sockaddr)
            sock.listen(128)
            sock.setblocking(False)
            return sock
        except OSError:
            if sock is not None:
                try:
                    sock.close()
                except OSError:
                    pass
            last_sock = None
    return last_sock


def bind_available_localhost_socket(
    host: str = "127.0.0.1",
    preferred_port: int = 8765,
    max_probes: int = 32,
) -> tuple[socket.socket, int]:
    """Bind `host` on `preferred_port..preferred_port+max_probes-1`, falling back to OS port `0`."""
    candidates: list[int] = []
    if preferred_port > 0:
        for offset in range(max(1, max_probes)):
            cand = preferred_port + offset
            if cand <= 65535:
                candidates.append(cand)
    candidates.append(0)

    for cand_port in candidates:
        sock = _try_bind_socket(host, cand_port)
        if sock is not None:
            actual_port = int(sock.getsockname()[1])
            return sock, actual_port

    raise OSError(
        f"Failed to bind an available localhost TCP port on {host!r} starting from {preferred_port}."
    )
