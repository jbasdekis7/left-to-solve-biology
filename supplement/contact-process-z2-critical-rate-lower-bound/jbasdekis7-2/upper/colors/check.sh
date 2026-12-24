#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -IS colors_compact.py
python3 -BS check.py colors.json
python3 -IS cross.py --stress 4 colors.json
python3 -BS negative.py colors.json
