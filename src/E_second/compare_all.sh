#!/bin/sh
# Line-by-line comparison of the logs of the two programs for the class verification (Lemma "numerE" of the paper).
# Usage (from the repository root):  sh src/E_second/compare_all.sh > results/raw/E_compare_logs.log
cd "$(dirname "$0")"; R=../../results/raw
python3 compare_logs.py $R/E_prog1_rerun_r5_AK.log          $R/E_prog2_r5_AK.log
python3 compare_logs.py $R/E_prog1_rerun_r4_AK.log          $R/E_prog2_r4_AK.log
python3 compare_logs.py $R/E_final_r5_KS_0385_049.log       $R/E_prog2_r5_KS.log
python3 compare_logs.py $R/E_prog1_rerun_r5_KS_049_05.log   $R/E_prog2_r5_KS.log
python3 compare_logs.py $R/E_prog1_rerun_r5_KS_049_05.log   $R/E_prog2_r5_KS_049_05_cap60.log
python3 compare_logs.py $R/E_final_r4_KS_02_033.log         $R/E_prog2_r4_KS.log
python3 compare_logs.py $R/E_prog1_rerun_r4_KS_033_0449.log $R/E_prog2_r4_KS.log
