#!/bin/sh
set -eu
if [ -n "${PYTHON:-}" ]; then
    PYTHON_CMD="${PYTHON}"
elif command -v python >/dev/null 2>&1; then
    PYTHON_CMD="python"
else
    PYTHON_CMD="python3"
fi
PYTHON_EXE="$("${PYTHON_CMD}" -c 'import sys; print(sys.executable)')"
"${PYTHON_EXE}" -m ruff check orfdata tests tools
"${PYTHON_EXE}" -m ty check --python "${PYTHON_EXE}" --error-on-warning
