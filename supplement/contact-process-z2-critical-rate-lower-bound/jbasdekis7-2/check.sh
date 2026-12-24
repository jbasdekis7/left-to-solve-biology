#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -IS pair375/verify.py
python3 -IS pair375/independent.py
python3 -BS meeting/verify.py square.json wide.json
python3 -IS meeting/independent.py square.json wide.json
python3 -IS reference.py
python3 -IS upper/signed4_compact.py
python3 -IS upper/conewin_compact.py
