#!/usr/bin/env bash
# Portable bwrap + optional systemd-run wrapper for OpenCode CLI (`opencode`) agents.
# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

set -euo pipefail

AGENT_BIN="${NUKLAIN_AGENT_BINARY:-opencode}"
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
  if [[ -z "$AGENT_PATH" && -n "$HOME_REAL" && -x "$HOME_REAL/.opencode/bin/$AGENT_BIN" ]]; then
    AGENT_PATH="$HOME_REAL/.opencode/bin/$AGENT_BIN"
  elif [[ -z "$AGENT_PATH" && -n "$HOME_REAL" && -x "$HOME_REAL/.local/bin/$AGENT_BIN" ]]; then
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

# Resolve SciCORE API key when requested and unset
if [[ "$AGENT_ARG" == *"scicore"* && -z "${LLM_PLATFORM_API_KEY:-}" && -n "$HOME_REAL" ]]; then
  if [[ -f "${HOME_REAL}/.opencode-secrets" ]]; then
    # shellcheck disable=SC1091
    source "${HOME_REAL}/.opencode-secrets"
  elif [[ -f "${HOME_REAL}/.bashrc" ]]; then
    LLM_PLATFORM_API_KEY="$(grep -E '^[[:space:]]*export[[:space:]]+LLM_PLATFORM_API_KEY=' "${HOME_REAL}/.bashrc" | tail -n 1 | sed -E "s/^[[:space:]]*export[[:space:]]+LLM_PLATFORM_API_KEY=['\"]?([^'\"]*)['\"]?[[:space:]]*$/\1/" || true)"
    export LLM_PLATFORM_API_KEY
  fi
fi

if [[ "${NUKLAIN_BWRAP_DRY_RUN:-0}" != "1" ]] && { [[ -n "${NUKLAIN_MCP_URL:-}" ]] || [[ "${NUKLAIN_MCP_STDIO:-0}" == "1" ]]; }; then
  OPENCODE_PROJECT_CFG="${TARGET_REAL}/opencode.json"
  PY_HELPER="$(command -v python3 2>/dev/null || command -v python 2>/dev/null || true)"
  if [[ -n "$PY_HELPER" ]]; then
    "$PY_HELPER" - "$OPENCODE_PROJECT_CFG" "${NUKLAIN_MCP_URL:-}" "${NUKLAIN_DAEMON_TOKEN:-}" "${NUKLAIN_MCP_STDIO:-0}" "${WS_REAL}" "${NUKLAIN_THINKING_MODE:-auto}" "${HOME_REAL}" <<'PYEOF'
import json
import pathlib
import shutil
import sys

out_path, mcp_url, token, stdio_flag, ws_real, thinking_mode, home_real = sys.argv[1:8]
if stdio_flag == "1":
    nkl_bin = shutil.which("nkl") or "nkl"
    nuklain_entry = {
        "type": "local",
        "command": [nkl_bin, "mcp", "--attach-ui", "--workspace", ws_real],
        "enabled": True,
    }
else:
    final_url = mcp_url.strip().rstrip("/")
    if token:
        sep = "&" if "?" in final_url else "?"
        final_url = f"{final_url}{sep}token={token}"
    nuklain_entry = {
        "type": "remote",
        "url": final_url,
        "enabled": True,
    }
    if token:
        nuklain_entry["headers"] = {"Authorization": f"Bearer {token}"}

payload = {
    "$schema": "https://opencode.ai/config.json",
    "mcp": {"nuklain": nuklain_entry},
}

mode_norm = (thinking_mode or "auto").strip().lower()
if mode_norm in {"off", "fast"} and home_real:
    user_oc_cfg = pathlib.Path(home_real) / ".config" / "opencode" / "opencode.json"
    if user_oc_cfg.is_file():
        try:
            user_data = json.loads(user_oc_cfg.read_text(encoding="utf-8"))
            raw_providers = user_data.get("provider") if isinstance(user_data, dict) else None
            if isinstance(raw_providers, dict):
                provider_patch = {}
                for prov_name, prov_cfg in raw_providers.items():
                    if not isinstance(prov_cfg, dict):
                        continue
                    opts = prov_cfg.get("options") if isinstance(prov_cfg.get("options"), dict) else {}
                    base_url = str(opts.get("baseURL") or "").lower()
                    is_local = (
                        "127.0.0.1" in base_url
                        or "localhost" in base_url
                        or "vllm" in str(prov_name).lower()
                        or "local" in str(prov_name).lower()
                    )
                    if not is_local:
                        continue
                    raw_models = prov_cfg.get("models")
                    if isinstance(raw_models, dict) and raw_models:
                        provider_patch[prov_name] = {
                            "models": {
                                m_id: {
                                    "options": {
                                        "chat_template_kwargs": {"enable_thinking": False},
                                    }
                                }
                                for m_id in raw_models
                            }
                        }
                if provider_patch:
                    payload["provider"] = provider_patch
        except Exception:
            pass

pathlib.Path(out_path).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
PYEOF
  elif [[ -n "${NUKLAIN_MCP_URL:-}" ]]; then
    _mcp_url="${NUKLAIN_MCP_URL%/}"
    if [[ -n "${NUKLAIN_DAEMON_TOKEN:-}" ]]; then
      _mcp_sep="?"
      [[ "$_mcp_url" == *\?* ]] && _mcp_sep="&"
      printf '{"$schema":"https://opencode.ai/config.json","mcp":{"nuklain":{"type":"remote","url":"%s%stoken=%s","headers":{"Authorization":"Bearer %s"},"enabled":true}}}\n' "$_mcp_url" "$_mcp_sep" "${NUKLAIN_DAEMON_TOKEN}" "${NUKLAIN_DAEMON_TOKEN}" > "$OPENCODE_PROJECT_CFG"
    else
      printf '{"$schema":"https://opencode.ai/config.json","mcp":{"nuklain":{"type":"remote","url":"%s","enabled":true}}}\n' "$_mcp_url" > "$OPENCODE_PROJECT_CFG"
    fi
  fi
  if [[ -f "$OPENCODE_PROJECT_CFG" ]]; then
    export OPENCODE_CONFIG_CONTENT='{"snapshot":false}'
  fi
fi

if [[ -z "${OPENCODE_CONFIG_CONTENT:-}" ]]; then
  export OPENCODE_CONFIG_CONTENT='{"snapshot":false}'
fi

# Enforce process resource caps
ulimit -c 0
ulimit -n 4096 2>/dev/null || true

SANDBOX_HOME="${HOME_REAL:-/tmp/nkl-home}"
ALLOWED_PATH=""
if [[ -n "$HOME_REAL" ]]; then
  ALLOWED_PATH="${HOME_REAL}/.pixi/bin:${HOME_REAL}/.opencode/bin:${HOME_REAL}/.cache/opencode/bin:${HOME_REAL}/.local/bin:/usr/local/bin:/usr/bin:/bin"
else
  ALLOWED_PATH="/usr/local/bin:/usr/bin:/bin"
fi

BWRAP_ARGS=(
  --die-with-parent
  --new-session
  --unshare-all
  --share-net
  --hostname sandbox
  --clearenv
)

for sys_link in /bin /sbin /lib /lib64 /lib32; do
  if [[ -L "$sys_link" ]]; then
    BWRAP_ARGS+=(--symlink "$(readlink "$sys_link")" "$sys_link")
  elif [[ -d "$sys_link" ]]; then
    BWRAP_ARGS+=(--ro-bind "$sys_link" "$sys_link")
  fi
done

for sys_dir in /usr /opt /nix /snap; do
  if [[ -d "$sys_dir" ]]; then
    BWRAP_ARGS+=(--ro-bind "$sys_dir" "$sys_dir")
  fi
done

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

# Mount strictly required OpenCode config/cache inside the isolated $HOME tmpfs
if [[ -n "$HOME_REAL" ]]; then
  if [[ -e "${HOME_REAL}/.pixi" ]]; then
    BWRAP_ARGS+=(--ro-bind "${HOME_REAL}/.pixi" "${SANDBOX_HOME}/.pixi")
  fi
  if [[ -e "${HOME_REAL}/.opencode" ]]; then
    BWRAP_ARGS+=(--ro-bind "${HOME_REAL}/.opencode" "${SANDBOX_HOME}/.opencode")
  fi
  if [[ -d "${HOME_REAL}/.config/opencode" ]]; then
    BWRAP_ARGS+=(--dir "${SANDBOX_HOME}/.config" --ro-bind "${HOME_REAL}/.config/opencode" "${SANDBOX_HOME}/.config/opencode" --ro-bind /dev/null "${SANDBOX_HOME}/.config/opencode/service.json")
  fi
  if [[ -e "${HOME_REAL}/.cache/opencode" ]]; then
    BWRAP_ARGS+=(--dir "${SANDBOX_HOME}/.cache" --ro-bind "${HOME_REAL}/.cache/opencode" "${SANDBOX_HOME}/.cache/opencode")
  fi
  BWRAP_ARGS+=(
    --dir "${SANDBOX_HOME}/.local"
    --dir "${SANDBOX_HOME}/.local/share"
    --tmpfs "${SANDBOX_HOME}/.local/share/opencode"
    --dir "${SANDBOX_HOME}/.local/state"
    --tmpfs "${SANDBOX_HOME}/.local/state/opencode"
  )
fi

# Bind the resolved binary directory read-only if located under $HOME
if [[ -n "$AGENT_PATH" && -n "$HOME_REAL" && "$AGENT_PATH" == "$HOME_REAL"/* ]]; then
  AGENT_DIR="$(dirname "$AGENT_PATH")"
  BWRAP_ARGS+=(--ro-bind "$AGENT_DIR" "$AGENT_DIR")
fi

# Guarantee USER and TERM are populated under `--clearenv`, then forward safe runtime + NuklAIn + OPENCODE vars
BWRAP_ARGS+=(
  --setenv USER "${USER:-$(id -un)}"
  --setenv TERM "${TERM:-xterm-256color}"
)
for var_name in \
  LANG LC_ALL \
  SSL_CERT_FILE SSL_CERT_DIR REQUESTS_CA_BUNDLE NODE_EXTRA_CA_CERTS \
  HTTP_PROXY HTTPS_PROXY NO_PROXY http_proxy https_proxy no_proxy \
  OPENCODE_CONFIG_CONTENT LLM_PLATFORM_API_KEY; do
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
INNER_CMD=("$EXEC_TARGET" "run" "--standalone" "--auto")
if [[ "${NUKLAIN_CLI_OUTPUT_FORMAT:-json}" != "text" ]]; then
  INNER_CMD+=("--format" "json")
fi
THINKING_MODE="${NUKLAIN_THINKING_MODE:-auto}"
if [[ "$THINKING_MODE" == "deep" ]]; then
  INNER_CMD+=("--thinking")
fi
if [[ -n "$AGENT_ARG" ]]; then
  if [[ "$AGENT_ARG" == -* ]]; then
    read -r -a _arg_parts <<<"$AGENT_ARG"
    INNER_CMD+=("${_arg_parts[@]}")
  else
    INNER_CMD+=(--agent "$AGENT_ARG")
  fi
fi
if [[ $# -gt 0 ]]; then
  PROMPT_ARG="$*"
  if [[ "$THINKING_MODE" == "off" ]]; then
    PROMPT_ARG="[Execution Mode: OFF / Direct — skip extended reasoning and call tools immediately.]
${PROMPT_ARG}"
  fi
  INNER_CMD+=("$PROMPT_ARG")
fi

if [[ "${NUKLAIN_BWRAP_DRY_RUN:-0}" == "1" ]]; then
  printf '%s\n' "$BWRAP_BIN" "${BWRAP_ARGS[@]}" "--" "${INNER_CMD[@]}"
  exit 0
fi

# Optional systemd-run --user cgroup isolation when user systemd bus is reachable
if command -v systemd-run >/dev/null 2>&1 && command -v systemctl >/dev/null 2>&1; then
  if systemctl --user show-environment >/dev/null 2>&1; then
    exec systemd-run --user --scope --quiet \
      -p "MemoryMax=${MEMORY_MAX}" \
      -p "CPUQuota=${CPU_QUOTA}" \
      -- "$BWRAP_BIN" "${BWRAP_ARGS[@]}" -- "${INNER_CMD[@]}"
  fi
fi

exec "$BWRAP_BIN" "${BWRAP_ARGS[@]}" -- "${INNER_CMD[@]}"
