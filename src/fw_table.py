#!/usr/bin/env python3
"""Residual ranges of p for Tokushige's Conjecture 2 after three earlier sources.

For 4 <= r <= 15 print the part of (2/(r+2), 1/2) on which the bound
M_r(n,p) <= bd_r(p) is NOT implied by any of
  AK : the weighted Ahlswede-Khachatrian theorem, p <= 2/(r+2);
  KS : the shortcut via Kupavskii-Shubin; intervals read from results/raw/ks_table.log
       (numerical, grid of 2000 points, see src/ks_table.py);
  FW : Frankl-Wang, Acta Math. Hungar. 169 (2023) 510-523, transferred to the p-biased measure:
       r=4: [0.35,1/2] (Theorem 1.13); r=5: [0.325,1/2], r=6: [0.35,1/2] (remark after
       Theorem 1.13, stated there without proof); r>=11: [1/2-1/(4(r+5)),1/2] (Theorem 1.14).
The point p=1/2 (Brace-Daykin theorem) is left out. For r=5,6 the residual is printed twice:
with and without the unproved remark of Frankl-Wang.  Neighbourhoods of 1/2 for r>=8
(Tokushige 2008) are unspecified and are not subtracted.
Usage: python3 src/fw_table.py > results/raw/fw_table.log
"""
import ast, os, re
from fractions import Fraction as Fr
here = os.path.dirname(os.path.abspath(__file__))
log = os.path.join(here, "..", "results", "raw", "ks_table.log")

def fw_range(r, with_remark=True):
    """lower end of the Frankl-Wang range (upper end is 1/2), or None"""
    if r == 4: return Fr(35, 100)
    if r == 5 and with_remark: return Fr(325, 1000)
    if r == 6 and with_remark: return Fr(35, 100)
    if r >= 11: return Fr(1, 2) - Fr(1, 4 * (r + 5))
    return None

def residual(lo, covered):
    """(lo, 1/2) minus the union of closed intervals in `covered`; returns open intervals"""
    cov = sorted(covered); out = []; x = lo
    for a, b in cov:
        if a > x: out.append((x, a))
        x = max(x, b)
    if x < 0.5: out.append((x, 0.5))
    return out

def fmt(iv):
    return " u ".join("(%.4f, %.4f)" % (a, b) for a, b in iv) if iv else "empty"

print("r  2/(r+2)  KS shortcut (from ks_table.log)      FW range        not implied by AK, KS shortcut or FW")
for line in open(log):
    m = re.match(r"(\d+) (\S+) (\[.*\]) root", line)
    r = int(m.group(1))
    if r > 15: continue
    lo = float(Fr(2, r + 2)); ks = [tuple(x) for x in ast.literal_eval(m.group(3))]
    for wr in ((True, False) if r in (5, 6) else (True,)):
        f = fw_range(r, wr)
        cov = list(ks) + ([(float(f), 0.5)] if f is not None else [])
        tag = "" if r not in (5, 6) else (" [with FW remark]" if wr else " [without FW remark]")
        print("%-2d %.4f   %-36s %-15s %s%s" % (r, lo, ks, ("[%.6f, 0.5]" % float(f)) if f is not None else "-", fmt(residual(lo, cov)), tag))
