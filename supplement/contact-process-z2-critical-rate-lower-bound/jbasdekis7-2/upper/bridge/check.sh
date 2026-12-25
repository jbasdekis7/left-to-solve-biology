#!/usr/bin/env bash
# Three separate exact integer programs at the rate 2499999/5000000.
set -euo pipefail
cd "$(dirname "$0")"
python3 -IS endpoint.py
python3 -BS quickcheck.py bridge_subhalf.json
python3 -BS cross.py --stress 3 bridge_subhalf.json
