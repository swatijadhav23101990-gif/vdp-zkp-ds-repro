#!/bin/sh
# Reproduces every computed result. Run from this directory. Total about 15 minutes on one core.
set -e
mkdir -p results figures
python3 certify.py            # Tables 7, 8 (exact output law of the sampler), k=24 and k=25
python3 fidelity_utility.py   # chi-square fidelity, black-box audit, utility (10^7 / 10^6 draws)
python3 attack_suite.py       # Table 5 (constraint-level emulation; fixed seed)
python3 analysis.py           # Table 6, Table 12, trust trajectories, gas model
python3 test_sampler_gadget.py  # gadget vs bit-exact emulation (386 instances)
python3 tamper.py 0 50 && python3 tamper.py 50 100   # tamper tests on the explicit R1CS (100 instances)
python3 counts.py             # Tables 9 and 10
python3 make_result_figs.py && python3 make_figs.py && python3 diagrams.py
