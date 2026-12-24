#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -IS markwin_compact.py
python3 -BS check.py markwin.json
python3 -IS cross.py --stress 4 markwin.json
python3 -BS geometry.py 2
python3 -BS negative.py markwin.json
