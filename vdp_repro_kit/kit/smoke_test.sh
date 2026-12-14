#!/bin/sh
# Quick check (~1-2 min): analytical tables, gadget-vs-emulation test, a short tamper run, constraint counts.
set -e
mkdir -p results figures
python3 analysis.py
python3 test_sampler_gadget.py
python3 tamper.py 0 10
python3 counts.py > /dev/null && echo "counts ok"
