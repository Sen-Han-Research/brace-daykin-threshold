#!/bin/sh
# Regime I, all runs (resumable: finished intervals are skipped). Two processes at a time.
cd "$(dirname "$0")"
( python3 reg1.py 5 0.05 0.5 1.005 logs/R1_5_c.log
  python3 reg1.py 5 0.005 0.05 1.01 logs/R1_5_b.log
  python3 reg1.py 5 0.001 0.005 1.01 logs/R1_5_a.log
  python3 reg1.py 4.875 0.05 0.4875 1.005 logs/R1_4875_c.log
  python3 reg1.py 4.875 0.005 0.05 1.005 logs/R1_4875_b.log ) > logs/queue1.out 2>&1 &
( python3 reg1.py 5 0.00055 0.001 1.01 logs/R1_5_a2.log
  python3 reg1.py 5 0.0003 0.00055 1.01 logs/R1_5_a3.log
  python3 reg1.py 4.875 0.001 0.005 1.01 logs/R1_4875_a.log
  python3 reg1.py 4.875 0.00055 0.001 1.01 logs/R1_4875_a2.log ) > logs/queue2.out 2>&1 &
wait
