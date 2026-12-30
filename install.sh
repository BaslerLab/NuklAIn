#!/usr/bin/env sh
# User-friendly isolated-folder installer wrapper for NuklAIn (POSIX).
# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

set -eu

SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
INSTALLER_PY="$SCRIPT_DIR/scripts/install_nuklain.py"

if [ ! -f "$INSTALLER_PY" ]; then
  echo "Error: NuklAIn installer script not found at $INSTALLER_PY" >&2
  exit 1
fi

is_py312_plus() {
  "$1" -c "import sys; raise SystemExit(0 if sys.version_info >= (3, 12) else 1)" >/dev/null 2>&1
}

find_uv() {
  if command -v uv >/dev/null 2>&1; then
    command -v uv
    return 0
  fi
  if [ -x "$HOME/.local/bin/uv" ]; then
    printf '%s\n' "$HOME/.local/bin/uv"
    return 0
  fi
  if [ -x "$HOME/.cargo/bin/uv" ]; then
    printf '%s\n' "$HOME/.cargo/bin/uv"
    return 0
  fi
  return 1
}

PYTHON_BIN=""

if [ -n "${NUKLAIN_PYTHON:-}" ] && [ -x "$NUKLAIN_PYTHON" ]; then
  PYTHON_BIN="$NUKLAIN_PYTHON"
else
  for cand_name in python3.12 python python3; do
    if command -v "$cand_name" >/dev/null 2>&1; then
      cand_path="$(command -v "$cand_name")"
      if is_py312_plus "$cand_path"; then
        PYTHON_BIN="$cand_path"
        break
      fi
    fi
  done

  if [ -z "$PYTHON_BIN" ]; then
    if UV_BIN="$(find_uv)"; then
      UV_PY="$("$UV_BIN" python find 3.12 2>/dev/null || true)"
      if [ -n "$UV_PY" ] && [ -x "$UV_PY" ]; then
        PYTHON_BIN="$UV_PY"
      fi
    fi
  fi

  if [ -z "$PYTHON_BIN" ] && command -v python3 >/dev/null 2>&1; then
    PYTHON_BIN="$(command -v python3)"
  fi
fi

if [ -z "$PYTHON_BIN" ]; then
  echo "Error: Python >= 3.12 is required (or install uv). Set NUKLAIN_PYTHON to override." >&2
  exit 1
fi

exec "$PYTHON_BIN" -B "$INSTALLER_PY" "$@"
