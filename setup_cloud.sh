#!/usr/bin/env bash
# One-time environment setup (Claude Code on the web, Linux, or macOS).
# Creates .venv with Python 3.11 + the pinned packages, then runs the
# synthetic demo as a smoke test. Needs PyPI and GitHub access (uv downloads
# Python 3.11); api.brain-map.org is only needed later, by fetch_data.py.
set -euo pipefail
cd "$(dirname "$0")"

if ! command -v uv >/dev/null 2>&1; then
  python3 -m pip install --quiet --user uv
  export PATH="$HOME/.local/bin:$PATH"
fi

[ -x .venv/bin/python ] || uv venv --python 3.11 .venv
uv pip install --quiet --python .venv/bin/python -r requirements.txt

.venv/bin/python --version
MPLBACKEND=Agg .venv/bin/python run_demo.py > /tmp/aibs_demo.log 2>&1 \
  && echo "Synthetic demo OK (log: /tmp/aibs_demo.log)" \
  || { echo "Synthetic demo FAILED, see /tmp/aibs_demo.log"; exit 1; }
