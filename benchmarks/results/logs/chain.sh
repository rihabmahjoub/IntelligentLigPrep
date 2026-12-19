#!/bin/bash
cd "$(dirname "$0")/.."
while pgrep -f "run_benchmark.py dock --max-tier 1" >/dev/null; do sleep 20; done
python3 run_benchmark.py dock --max-tier 3 > results/dock_t23.log 2>&1
