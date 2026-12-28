#!/bin/sh
# Regime II, all parameter sets (each run takes 1-3 minutes; rerun from scratch, logs are appended)
cd "$(dirname "$0")"
python3 reg2.py 5 0.0003 0.1 3.6 1.01 logs/R2_5_q3e-4.log
python3 reg2.py 4.8125 0.0001 0.1 3.6 1.005 logs/R2_4.8125.log
python3 reg2.py 4.875 0.0001 0.1 3.6 1.005 logs/R2_4.875.log
