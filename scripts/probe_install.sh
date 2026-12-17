#!/usr/bin/env bash
set -euo pipefail

# Probe pip/uv install friction for a list of package specs (e.g. "." or "qutip").
# Usage: ./scripts/probe_install.sh "." qutip

PYTHON_VER=$(python3 --version 2>&1 || true)
echo "Date: $(date -Iseconds)"
echo "Python: ${PYTHON_VER}"
echo "uv: $(uv --version 2>&1 || true)"
echo "---"

for pkg in "$@"; do
  tmp_dir=$(mktemp -d /tmp/qst-probe-XXXXXX)
  err_file="${tmp_dir}/stderr.log"
  start_ns=$(date +%s%N)

  if uv venv "${tmp_dir}/venv" >/dev/null 2>"${err_file}" && \
     uv pip install --python "${tmp_dir}/venv/bin/python" "${pkg}" >/dev/null 2>>"${err_file}"; then
    end_ns=$(date +%s%N)
    elapsed_s=$(awk "BEGIN { printf \"%.2f\", (${end_ns} - ${start_ns}) / 1e9 }")
    pkg_count=$(uv pip freeze --python "${tmp_dir}/venv/bin/python" | wc -l | tr -d ' ')
    echo "pkg=${pkg} status=OK seconds=${elapsed_s} packages=${pkg_count}"
  else
    end_ns=$(date +%s%N)
    elapsed_s=$(awk "BEGIN { printf \"%.2f\", (${end_ns} - ${start_ns}) / 1e9 }")
    echo "pkg=${pkg} status=FAIL seconds=${elapsed_s} packages=0"
    echo "stderr:"
    cat "${err_file}"
  fi

  rm -rf "${tmp_dir}"
done
