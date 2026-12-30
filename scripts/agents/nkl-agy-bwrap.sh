#!/usr/bin/env bash
# Portable bwrap + optional systemd-run wrapper for Antigravity CLI (`agy`) agents.
# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

set -euo pipefail

AGENT_BIN="${NUKLAIN_AGENT_BINARY:-agy}"
AGENT_ARG="${NUKLAIN_AGENT_ARG:-}"
WORKSPACE_ROOT="${NUKLAIN_WORKSPACE_ROOT:-$PWD}"
WORKSPACE_MODE="${NUKLAIN_WORKSPACE_MODE:-subfolder}"
BWRAP_BIN="${NUKLAIN_BWRAP_BIN:-bwrap}"
MEMORY_MAX="${NUKLAIN_MEMORY_MAX:-4G}"
CPU_QUOTA="${NUKLAIN_CPU_QUOTA:-400%}"

if [[ -n "${NUKLAIN_TARGET_DIR:-}" ]]; then
  TARGET_DIR="$NUKLAIN_TARGET_DIR"
  if [[ $# -ge 1 && "$1" == "$TARGET_DIR" ]]; then
    shift
  fi
elif [[ $# -ge 1 && -d "$1" ]]; then
  TARGET_DIR="$1"
  shift
else
  TARGET_DIR="${WORKSPACE_ROOT}/.nuklain/agent_work"
fi

if ! command -v "$BWRAP_BIN" >/dev/null 2>&1; then
  echo "ERROR: bwrap binary not found: $BWRAP_BIN" >&2
  exit 127
fi

WS_REAL="$(realpath -m -- "$WORKSPACE_ROOT")"
TARGET_REAL="$(realpath -m -- "$TARGET_DIR")"
HOME_REAL=""
if [[ -n "${HOME:-}" ]]; then
  HOME_REAL="$(realpath -m -- "$HOME")"
fi

# Strict subfolder workspace containment guard (zero root/home/parent/Examples/.git escapes)
if [[ -z "$TARGET_REAL" || "$TARGET_REAL" == "/" || ( -n "$HOME_REAL" && "$TARGET_REAL" == "$HOME_REAL" ) ]]; then
  echo "ERROR: Refusing unsafe agent target directory: $TARGET_REAL" >&2
  exit 2
fi

if [[ "$WORKSPACE_MODE" == "active_workspace" ]]; then
  if [[ "$TARGET_REAL" != "$WS_REAL" && "$TARGET_REAL" != "$WS_REAL"/* ]]; then
    echo "ERROR: Target directory ($TARGET_REAL) escapes workspace root ($WS_REAL)." >&2
    exit 2
  fi
else
  if [[ "$TARGET_REAL" != "$WS_REAL"/* ]]; then
    echo "ERROR: Subfolder target ($TARGET_REAL) must reside strictly inside workspace root ($WS_REAL)." >&2
    exit 2
  fi
fi

REL_TARGET="${TARGET_REAL#"$WS_REAL"/}"
REL_LOWER="$(printf '%s' "$REL_TARGET" | tr '[:upper:]' '[:lower:]')"
if [[ "$REL_LOWER" == "examples" || "$REL_LOWER" == examples/* || "$REL_LOWER" == */examples || "$REL_LOWER" == */examples/* ]]; then
  echo "ERROR: Refusing protected Examples/ target path." >&2
  exit 2
fi
if [[ "$REL_LOWER" == ".git" || "$REL_LOWER" == .git/* || "$REL_LOWER" == */.git || "$REL_LOWER" == */.git/* ]]; then
  echo "ERROR: Refusing protected .git/ target path." >&2
  exit 2
fi

mkdir -p -- "$TARGET_REAL"

AGENT_PATH=""
if [[ "$AGENT_BIN" == */* ]]; then
  if [[ -x "$AGENT_BIN" ]]; then
    AGENT_PATH="$(realpath -m -- "$AGENT_BIN")"
  fi
else
  AGENT_PATH="$(command -v "$AGENT_BIN" 2>/dev/null || true)"
  if [[ -z "$AGENT_PATH" && -n "$HOME_REAL" && -x "$HOME_REAL/.local/bin/$AGENT_BIN" ]]; then
    AGENT_PATH="$HOME_REAL/.local/bin/$AGENT_BIN"
  fi
  if [[ -n "$AGENT_PATH" ]]; then
    AGENT_PATH="$(realpath -m -- "$AGENT_PATH")"
  fi
fi

if [[ -z "$AGENT_PATH" && "${NUKLAIN_BWRAP_DRY_RUN:-0}" != "1" ]]; then
  echo "ERROR: Agent binary not found or not executable: $AGENT_BIN" >&2
  exit 127
fi

# Stage project-local .agents/mcp_config.json (merged with host ~/.gemini/config/mcp_config.json
# without mutating host files) pointing strictly at the active NuklAIn /mcp server
MCP_STAGED_PATH="${TARGET_REAL}/.agents/mcp_config.json"
MCP_STAGE_ACTIVE=0
if [[ -n "${NUKLAIN_MCP_URL:-}" ]]; then
  MCP_STAGE_ACTIVE=1
  if [[ "${NUKLAIN_BWRAP_DRY_RUN:-0}" != "1" ]]; then
    mkdir -p -- "${TARGET_REAL}/.agents"
    HOST_MCP_CFG=""
    if [[ -n "$HOME_REAL" && -f "${HOME_REAL}/.gemini/config/mcp_config.json" ]]; then
      HOST_MCP_CFG="${HOME_REAL}/.gemini/config/mcp_config.json"
    fi
    PY_HELPER="$(command -v python3 2>/dev/null || command -v python 2>/dev/null || true)"
    if [[ -n "$PY_HELPER" ]]; then
      "$PY_HELPER" - "$HOST_MCP_CFG" "$MCP_STAGED_PATH" "${NUKLAIN_MCP_URL}" "${NUKLAIN_DAEMON_TOKEN:-}" <<'PYEOF'
import json
import pathlib
import sys

host_path, out_path, mcp_url, token = sys.argv[1:5]
data = {}
if host_path:
    try:
        loaded = json.loads(pathlib.Path(host_path).read_text(encoding="utf-8"))
        if isinstance(loaded, dict):
            data = loaded
    except Exception:
        data = {}

servers = data.get("mcpServers")
if not isinstance(servers, dict):
    servers = {}
entry = {"url": mcp_url.rstrip("/")}
if token:
    sep = "&" if "?" in entry["url"] else "?"
    entry["url"] = f"{entry['url']}{sep}token={token}"
    entry["headers"] = {"Authorization": f"Bearer {token}"}
servers["nuklain"] = entry
data["mcpServers"] = servers
pathlib.Path(out_path).write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
PYEOF
    else
      if [[ -n "${NUKLAIN_DAEMON_TOKEN:-}" ]]; then
        _mcp_sep="?"
        [[ "${NUKLAIN_MCP_URL%/}" == *\?* ]] && _mcp_sep="&"
        printf '{"mcpServers":{"nuklain":{"url":"%s%stoken=%s","headers":{"Authorization":"Bearer %s"}}}}\n' "${NUKLAIN_MCP_URL%/}" "$_mcp_sep" "${NUKLAIN_DAEMON_TOKEN}" "${NUKLAIN_DAEMON_TOKEN}" > "$MCP_STAGED_PATH"
      else
        printf '{"mcpServers":{"nuklain":{"url":"%s"}}}\n' "${NUKLAIN_MCP_URL%/}" > "$MCP_STAGED_PATH"
      fi
    fi
  fi
fi

# Enforce process resource caps
ulimit -c 0
ulimit -n 4096 2>/dev/null || true

SANDBOX_HOME="${HOME_REAL:-/tmp/nkl-home}"
ALLOWED_PATH=""
if [[ -n "$HOME_REAL" ]]; then
  ALLOWED_PATH="${HOME_REAL}/.pixi/bin:${HOME_REAL}/.local/bin:/usr/local/bin:/usr/bin:/bin"
else
  ALLOWED_PATH="/usr/local/bin:/usr/bin:/bin"
fi

if [[ "${NUKLAIN_AGY_HOST_IDENTITY:-0}" == "1" ]]; then
  BWRAP_ARGS=(
    --unshare-pid
    --unshare-ipc
    --die-with-parent
    --clearenv
  )
else
  BWRAP_ARGS=(
    --die-with-parent
    --new-session
    --unshare-all
    --share-net
    --hostname sandbox
    --clearenv
  )
fi

for sys_link in /bin /sbin /lib /lib64 /lib32; do
  if [[ -L "$sys_link" ]]; then
    BWRAP_ARGS+=(--symlink "$(readlink "$sys_link")" "$sys_link")
  elif [[ -d "$sys_link" ]]; then
    BWRAP_ARGS+=(--ro-bind "$sys_link" "$sys_link")
  fi
done

SYS_DIRS=(/usr /opt /nix /snap)
if [[ "${NUKLAIN_AGY_HOST_IDENTITY:-0}" == "1" ]]; then
  SYS_DIRS+=(/etc)
fi
for sys_dir in "${SYS_DIRS[@]}"; do
  if [[ -d "$sys_dir" ]]; then
    BWRAP_ARGS+=(--ro-bind "$sys_dir" "$sys_dir")
  fi
done

# Selectively bind network/TLS /etc files (excluding /etc/machine-id) so standalone agy OAuth matches `agy-bwrap`
if [[ "${NUKLAIN_AGY_HOST_IDENTITY:-0}" != "1" ]]; then
  for etc_item in \
    /etc/alternatives \
    /etc/resolv.conf \
    /etc/hosts \
    /etc/nsswitch.conf \
    /etc/ssl \
    /etc/ca-certificates \
    /etc/localtime; do
    if [[ -e "$etc_item" ]]; then
      BWRAP_ARGS+=(--ro-bind "$etc_item" "$etc_item")
    fi
  done
  if [[ -e /mnt/wsl/resolv.conf ]]; then
    BWRAP_ARGS+=(--dir /mnt --dir /mnt/wsl --ro-bind /mnt/wsl/resolv.conf /mnt/wsl/resolv.conf)
  fi
fi

if [[ -d /run/systemd/resolve ]]; then
  BWRAP_ARGS+=(--dir /run/systemd --ro-bind /run/systemd/resolve /run/systemd/resolve)
fi

BWRAP_ARGS+=(
  --dev /dev
  --proc /proc
  --tmpfs /tmp
  --tmpfs "$SANDBOX_HOME"
  --dir /workspace
  --bind "$TARGET_REAL" /workspace
  --chdir /workspace
  --setenv HOME "$SANDBOX_HOME"
  --setenv TMPDIR /tmp
  --setenv PATH "$ALLOWED_PATH"
  --setenv XDG_CONFIG_HOME "${SANDBOX_HOME}/.config"
  --setenv XDG_DATA_HOME "${SANDBOX_HOME}/.local/share"
  --setenv XDG_CACHE_HOME "${SANDBOX_HOME}/.cache"
)

# Mount Antigravity CLI runtime read-only and stage small OAuth/config files via /tmp/.nkl-agy-host-ro
# so the sandbox can copy them into writable tmpfs $HOME/.gemini without EROFS on token refresh.
HAS_RO_STAGE=0
if [[ -n "$HOME_REAL" ]]; then
  if [[ -e "${HOME_REAL}/.pixi" ]]; then
    BWRAP_ARGS+=(--ro-bind "${HOME_REAL}/.pixi" "${SANDBOX_HOME}/.pixi")
  fi

  BWRAP_ARGS+=(--dir "${SANDBOX_HOME}/.gemini" --dir "${SANDBOX_HOME}/.gemini/config")
  if [[ -d "${HOME_REAL}/.gemini/config" ]]; then
    BWRAP_ARGS+=(--dir /tmp/.nkl-agy-host-ro --ro-bind "${HOME_REAL}/.gemini/config" /tmp/.nkl-agy-host-ro/config)
    HAS_RO_STAGE=1
  fi
  if [[ "$MCP_STAGE_ACTIVE" == "1" ]]; then
    if [[ -f "$MCP_STAGED_PATH" || "${NUKLAIN_BWRAP_DRY_RUN:-0}" == "1" ]]; then
      BWRAP_ARGS+=(--ro-bind "$MCP_STAGED_PATH" "${SANDBOX_HOME}/.gemini/config/mcp_config.json")
    fi
  fi

  for top_oauth in jetski-standalone-oauth-token oauth_creds.json; do
    if [[ -e "${HOME_REAL}/.gemini/${top_oauth}" ]]; then
      BWRAP_ARGS+=(--dir /tmp/.nkl-agy-host-ro --ro-bind "${HOME_REAL}/.gemini/${top_oauth}" "/tmp/.nkl-agy-host-ro/${top_oauth}")
      HAS_RO_STAGE=1
    fi
  done

  if [[ -d "${HOME_REAL}/.gemini/antigravity-cli" ]]; then
    BWRAP_ARGS+=(--dir "${SANDBOX_HOME}/.gemini/antigravity-cli")
    for ro_asset in builtin bin/webm_encoder; do
      if [[ -e "${HOME_REAL}/.gemini/antigravity-cli/${ro_asset}" ]]; then
        if [[ "$ro_asset" == */* ]]; then
          BWRAP_ARGS+=(--dir "${SANDBOX_HOME}/.gemini/antigravity-cli/$(dirname "$ro_asset")")
        fi
        BWRAP_ARGS+=(--ro-bind "${HOME_REAL}/.gemini/antigravity-cli/${ro_asset}" "${SANDBOX_HOME}/.gemini/antigravity-cli/${ro_asset}")
      fi
    done
    for rw_item in antigravity-oauth-token settings.json installation_id jetski_state.pbtxt; do
      if [[ -e "${HOME_REAL}/.gemini/antigravity-cli/${rw_item}" ]]; then
        BWRAP_ARGS+=(--dir /tmp/.nkl-agy-host-ro --dir /tmp/.nkl-agy-host-ro/antigravity-cli --ro-bind "${HOME_REAL}/.gemini/antigravity-cli/${rw_item}" "/tmp/.nkl-agy-host-ro/antigravity-cli/${rw_item}")
        HAS_RO_STAGE=1
      fi
    done
  fi
fi

# Optionally forward D-Bus session bus & OS keyring socket when explicitly requested (`0` by default to match standalone `agy-bwrap`)
UID_NUM="$(id -u)"
ALLOW_DBUS="${NUKLAIN_ALLOW_DBUS_KEYRING:-0}"
if [[ "$ALLOW_DBUS" == "1" ]]; then
  if [[ -S "/run/user/${UID_NUM}/bus" ]]; then
    BWRAP_ARGS+=(--dir /run/user --dir "/run/user/${UID_NUM}" --bind "/run/user/${UID_NUM}/bus" "/run/user/${UID_NUM}/bus")
  fi
  if [[ -d "/run/user/${UID_NUM}/keyring" ]]; then
    BWRAP_ARGS+=(--dir /run/user --dir "/run/user/${UID_NUM}" --bind "/run/user/${UID_NUM}/keyring" "/run/user/${UID_NUM}/keyring")
  fi
  if [[ -n "${DBUS_SESSION_BUS_ADDRESS:-}" ]]; then
    BWRAP_ARGS+=(--setenv DBUS_SESSION_BUS_ADDRESS "${DBUS_SESSION_BUS_ADDRESS}")
  fi
fi

# Bind the resolved binary directory read-only if located under $HOME
if [[ -n "$AGENT_PATH" && -n "$HOME_REAL" && "$AGENT_PATH" == "$HOME_REAL"/* ]]; then
  AGENT_DIR="$(dirname "$AGENT_PATH")"
  BWRAP_ARGS+=(--ro-bind "$AGENT_DIR" "$AGENT_DIR")
fi

# Guarantee USER and TERM are always populated inside `--clearenv`, then forward safe runtime & Gemini vars
BWRAP_ARGS+=(
  --setenv USER "${USER:-$(id -un)}"
  --setenv TERM "${TERM:-xterm-256color}"
)
for var_name in \
  LANG LC_ALL \
  GEMINI_API_KEY GOOGLE_API_KEY \
  SSL_CERT_FILE SSL_CERT_DIR REQUESTS_CA_BUNDLE NODE_EXTRA_CA_CERTS \
  HTTP_PROXY HTTPS_PROXY NO_PROXY http_proxy https_proxy no_proxy; do
  if [[ -n "${!var_name+x}" && -n "${!var_name}" ]]; then
    BWRAP_ARGS+=(--setenv "$var_name" "${!var_name}")
  fi
done

while IFS= read -r nkl_var; do
  [[ -z "$nkl_var" ]] && continue
  BWRAP_ARGS+=(--setenv "$nkl_var" "${!nkl_var}")
done < <(compgen -e NUKLAIN_ || true)

if [[ -n "${NUKLAIN_API_KEY_ENV:-}" && "${NUKLAIN_API_KEY_ENV}" =~ ^[A-Za-z_][A-Za-z0-9_]*$ ]]; then
  KEY_ENV="${NUKLAIN_API_KEY_ENV}"
  if [[ -n "${!KEY_ENV+x}" && -n "${!KEY_ENV}" ]]; then
    BWRAP_ARGS+=(--setenv "$KEY_ENV" "${!KEY_ENV}")
  fi
fi

EXEC_TARGET="${AGENT_PATH:-$AGENT_BIN}"
INNER_CMD=("$EXEC_TARGET")
if [[ -n "$AGENT_ARG" ]]; then
  if [[ "$AGENT_ARG" == -* ]]; then
    read -r -a _arg_parts <<<"$AGENT_ARG"
    INNER_CMD+=("${_arg_parts[@]}")
  else
    INNER_CMD+=(--agent "$AGENT_ARG")
  fi
fi
INNER_CMD+=(--dangerously-skip-permissions)
THINKING_MODE="${NUKLAIN_THINKING_MODE:-auto}"
if [[ "$THINKING_MODE" == "off" || "$THINKING_MODE" == "fast" ]]; then
  INNER_CMD+=(--effort low)
elif [[ "$THINKING_MODE" == "deep" ]]; then
  INNER_CMD+=(--effort high)
else
  INNER_CMD+=(--effort medium)
fi
if [[ "${NUKLAIN_CLI_OUTPUT_FORMAT:-stream-json}" != "text" ]]; then
  INNER_CMD+=(--output-format stream-json)
fi
if [[ $# -gt 0 ]]; then
  PROMPT_ARG="$*"
  if [[ "$THINKING_MODE" == "off" ]]; then
    PROMPT_ARG="[Execution Mode: OFF / Direct — skip extended reasoning and call tools immediately.]
${PROMPT_ARG}"
  fi
  INNER_CMD+=(-p "$PROMPT_ARG")
fi

STAGE_OAUTH_CMD='mkdir -p "$HOME/.gemini/config" "$HOME/.gemini/antigravity-cli"; if [ -d /tmp/.nkl-agy-host-ro/config ]; then for f in /tmp/.nkl-agy-host-ro/config/*; do [ -e "$f" ] || continue; b="$(basename "$f")"; [ "$b" = "mcp_config.json" ] && continue; [ -e "$HOME/.gemini/config/$b" ] || cp -r "$f" "$HOME/.gemini/config/$b" 2>/dev/null || true; done; fi; for f in jetski-standalone-oauth-token oauth_creds.json; do [ -e "/tmp/.nkl-agy-host-ro/$f" ] && [ ! -e "$HOME/.gemini/$f" ] && cp -p "/tmp/.nkl-agy-host-ro/$f" "$HOME/.gemini/$f" 2>/dev/null || true; done; for f in antigravity-oauth-token settings.json installation_id jetski_state.pbtxt; do [ -e "/tmp/.nkl-agy-host-ro/antigravity-cli/$f" ] && [ ! -e "$HOME/.gemini/antigravity-cli/$f" ] && cp -p "/tmp/.nkl-agy-host-ro/antigravity-cli/$f" "$HOME/.gemini/antigravity-cli/$f" 2>/dev/null || true; done; exec "$@"'

if [[ "$HAS_RO_STAGE" == "1" ]]; then
  SANDBOX_EXEC=(sh -c "$STAGE_OAUTH_CMD" _ "${INNER_CMD[@]}")
else
  SANDBOX_EXEC=("${INNER_CMD[@]}")
fi

if [[ "${NUKLAIN_BWRAP_DRY_RUN:-0}" == "1" ]]; then
  printf '%s\n' "$BWRAP_BIN" "${BWRAP_ARGS[@]}" "--" "${SANDBOX_EXEC[@]}"
  exit 0
fi

# Optional systemd-run --user cgroup isolation when user systemd bus is reachable
if command -v systemd-run >/dev/null 2>&1 && command -v systemctl >/dev/null 2>&1; then
  if systemctl --user show-environment >/dev/null 2>&1; then
    exec systemd-run --user --scope --quiet \
      -p "MemoryMax=${MEMORY_MAX}" \
      -p "CPUQuota=${CPU_QUOTA}" \
      -- "$BWRAP_BIN" "${BWRAP_ARGS[@]}" -- "${SANDBOX_EXEC[@]}"
  fi
fi

exec "$BWRAP_BIN" "${BWRAP_ARGS[@]}" -- "${SANDBOX_EXEC[@]}"
