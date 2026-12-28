# brace-daykin-threshold

Paper, programs, logs and certificates for

> Sen Han, *Non-trivial multiply intersecting families under the p-biased measure: Tokushige's conjecture,
> the threshold above 1/2, and t-intersecting families* (draft, 28 December 2026).

**Status.** Draft. The proofs have not yet been independently verified by other mathematicians.
The paper has not been submitted to a journal.

## Main results

A family of subsets of [n] is *r-wise t-intersecting* if any r members share at least t elements, and
*non-trivial* if fewer than t elements lie in all members. Let BD_r = {F : |F ∩ [r+1]| ≥ r} (the Brace–Daykin
family) and let μ_p be the p-biased measure.

* **Tokushige's conjecture (t = 1).** For every r ≥ 4, every n ≥ r+1 and 1/r ≤ p ≤ 1/2, BD_r has the largest
  p-biased measure among non-trivial r-wise intersecting families, and it is the only optimal family up to
  isomorphism (Theorem 1.1). By hand for r ≥ 7; exact linear programming certificates for r = 4, 5, 6.
* **Above 1/2.** BD_r remains the unique optimum for p > 1/2 whenever r ≥ 5/(1−p) (Theorem 1.3, computer-assisted;
  constants 4.875 and 4.8125 on sub-ranges). Proved by hand: r ≥ min(106/q², 330/q) with q = 1−p, and r ≥ 24 for
  p ≤ 2/3 (Theorems 1.2, 1.8 and Corollary 1.5).
* **General t.** For r ≥ 6 and 1/(t+r−1) ≤ p ≤ 1/2 the family K_1 = {F : |F ∩ [t+r]| ≥ t+r−1} is the unique optimal
  non-trivial family whenever it is not larger than the trivial family, with partial results for r = 4, 5 and
  analogues for p ≥ 1/2 (Theorems 1.6, 1.8); the ranges of p are explicit.

**What was known before.** The bound of the conjecture for p ≤ 2/(r+2) (Ahlswede–Khachatrian); for r = 4 and
p ≥ 0.35 by transfer from uniform theorems of Frankl–Wang (for r = 5, p ≥ 0.325 and r = 6, p ≥ 0.35 as stated there
without proof); near p = 1/2 by Frankl–Tokushige and by Tokushige (r ≥ 8, with uniqueness); on some sub-intervals for
r ≥ 6 via a recent preprint of Kupavskii and Shubin. For general t: at p = 1/2 by Frankl (r ≥ 5) and on unspecified
neighbourhoods of 1/2 by Tokushige. Above 1/2 optimality was known only near 1/2 (Frankl–Tokushige for r ≥ 13,
Tokushige for r ≥ 8).
**What is new.** The conjecture on the whole interval for every r ≥ 4, with uniqueness away from those
neighbourhoods; the explicit thresholds above 1/2; explicit ranges of p for general t. Section 1 and Table 1 of
the paper state precisely which sub-intervals were and were not covered by earlier work. The literature search
was not exhaustive.

## Layout

| path | content |
|---|---|
| `paper/` | `brace-daykin-threshold.tex`, `.pdf` (68 pages) |
| `src/` | main programs: certificate checker and generator, exact checks of one-variable inequalities, class verification (`E_verify/`, second program `E_second/`), interval-arithmetic box loops (`mycheckF.py`, `reg2D.py`), enumerations for small n |
| `results/cert/` | linear programming certificates `r4.jsonl`, `r5.jsonl`, `r6.jsonl` |
| `results/raw/` | logs of the runs quoted in the paper |
| `verify2/` | independent second implementation of the box loops of Section 6 (see `verify2/README.md`) |
| `checks/` | further programs and logs quoted in the paper: second implementations, re-runs, brute-force sanity tests, floating point explorations. `cert/` certificates; `phi/` inequality (3.2); `general_t/`, `classes/`, `small_p_r4/` Section 7; `above_t/` Theorem 1.8 and the evidence for Conjecture 7.15; `windows/`, `threshold/` Section 6; `small_n/` Section 8; `ks_shortcut/` Observation 1.17 (Section 1). Sub-folders `second/` hold separately written programs |
| `check_paths.py` | checks that every file named in the paper exists here |
| `SHA256SUMS` | checksums of all files |

Every program or log named in the paper in typewriter type is a path in this repository (bare file names refer to
the folder named just before them). `python3 check_paths.py paper/brace-daykin-threshold.tex` verifies this.

Docstrings of some scripts use working labels that differ from the numbering of the paper: "Lemma S" is the savings
lemma (Lemma 7.1), "Lemma E1" its extension (Lemma 7.9), "Proposition E3" the class bound (Proposition 7.11),
"Lemma X'" the walk lemma with windows (Lemma 6.1), "Corollary 1" the options (LA'), (GA') of Lemma 6.3.

## Reproducing the computer-assisted checks

Requirements: Python 3.13 with mpmath 1.3.0, numpy and scipy (runs recorded here used numpy 2.5.3, scipy 1.18.1);
a C++ compiler for the enumerations. scipy is needed only to *generate* certificates (`src/gen_cert.py`, which
calls `scipy.optimize.linprog`); checking them uses only the Python standard library.
All commands are run from the repository root unless stated. Times are for one core of an ordinary machine.

| statement in the paper | command | expected last line | time |
|---|---|---|---|
| Lemma 3.2, inequality (3.2) | `python3 src/check_r7.py` | `rho>=7/2: need (rho-1)/2>=5/4 > 0.675610990624522` (first line: `certified, min margin 0.2208...`) | < 1 s |
| same, second script | `python3 checks/phi/check_const.py` | compare with `checks/phi/logs/check_const.log` | seconds |
| Proposition 4.2, certificates, first checker | `python3 src/check_cert.py results/cert/r6.jsonl` (also `r5`, `r4`) | `r=6 N=7 intervals=22 leaves=114 covered up to 1/2 COMPLETE`; `r=5 N=8 intervals=19 leaves=515 ... COMPLETE`; `r=4 N=9 intervals=23 leaves=1434 ... COMPLETE` | < 1 s, < 1 s, 4 s |
| same, independent checker | `python3 src/run_indep_check.py 6 5 4` (appends to `results/raw/indep_check.log`) | `r=6 N0=7 ACCEPT intervals 22 leaves 114 min rel margin 0.0087 ...`; `r=5 ... 0.0003527 ...`; `r=4 N0=9 ACCEPT intervals 23 leaves 1434 min rel margin 3.449e-05 ...` | seconds |
| inequality (5.1) | `python3 src/check_above.py 24 400` | `r>=24, p in [1/2,2/3], u=3: (r-1)/3 > W(p) certified on 400 subintervals; min margin 0.2173 near p=0.6663` | 1 s |
| Lemma 7.5 | `python3 checks/general_t/verify.py 5 1/5 77/200 2000` and `... 6 1/5 1/2 1500` | `ALL THREE CASES VERIFIED (B_k<0)`; logs `checks/general_t/logs/verify_r5.log`, `verify_r6.log` | minutes |
| same, second program | `python3 checks/general_t/second/ref_verify.py 5 1/5 77/200 3000`, `... 6 1/5 1/2 1000` (fifth argument `1`: every N) | `ALL NEGATIVE`; logs in `checks/general_t/second/` | minutes |
| Lemma 7.12 (classes, r = 4, 5) | `cd src/E_verify && python3 verify_E.py r p_lo p_hi M AK\|KS`, e.g. `python3 verify_E.py 5 77/200 1859/4000 319 AK` | `... ALL VERIFIED (B<0); largest certified value ...`; logs `results/raw/E_prog1_rerun_*.log`, `E_final_*.log` | minutes to tens of minutes per run |
| same, second program | `cd src/E_second && python3 ref_verify.py r p_lo p_hi M AK\|KS` | `DONE ... ALL OK ...`; logs `results/raw/E_prog2_*.log`; comparison `sh src/E_second/compare_all.sh` → `results/raw/E_compare_logs.log` | as above |
| Proposition 6.8 (Regime I) | `cd src && python3 mycheckF.py C qlo qhi ratio 1.03 40 A+E1` with the nine argument sets listed in the proof, e.g. `python3 mycheckF.py 5 0.05 0.5 1.005 1.03 40 A+E1` | `RESULT C=5 q in [0.050000000000000003,0.5) mode=A+E1: ALL VERIFIED ; intervals=462 ; ...`; logs `results/raw/F5_*.log`, `F4875_*.log` | 20 s to 4 min per run, about 15 min in all |
| Proposition 6.9 (Regime II) | `cd src && python3 reg2D.py 5 0.0003 128 0.1 3.6 1.01` and `python3 reg2D.py 4.8125 0.0001 128 0.1 3.6 1.005` | `RESULT ... ALL VERIFIED ; boxes=23146 ...` / `boxes=90930`; logs `results/raw/reg2D_5_q3e-4.log`, `reg2D_4.8125.log` | 40 s, 2 min |
| Propositions 6.8, 6.9, second implementation | `cd verify2 && ./run_reg1.sh && ./run_reg2.sh && python3 check_logs.py` | see `verify2/README.md` | about 8 min and 3 min of CPU |
| Table 3 (small n) | `python3 src/table3.py` and `python3 src/table3.py 3,6` (compiles `src/enum7.cpp`) | logs `results/raw/table3_enum.log`, `table3_enum_36.log` | minutes; row (3,6) about 2 min |

Short test runs made from this folder on 28 December 2026 (Python 3.13.18, mpmath 1.3.0, numpy 2.5.3, scipy 1.18.1):

```
$ python3 src/check_r7.py
r>=7, rho in [1,7/2]: certified, min margin 0.22080027593004442 near rho 1.185
rho>=7/2: need (rho-1)/2>=5/4 > 0.675610990624522
$ python3 src/check_above.py 24 400
r>=24, p in [1/2,2/3], u=3: (r-1)/3 > W(p) certified on 400 subintervals; min margin 0.2173 near p=0.6663
$ python3 src/check_cert.py results/cert/r6.jsonl
r=6 N=7 intervals=22 leaves=114 covered up to 1/2 COMPLETE
$ python3 src/mycheckF.py 5 0.45 0.5 1.005 1.03 40 A+E1 | tail -1
RESULT C=5 q in [0.45000000000000001,0.5) mode=A+E1: ALL VERIFIED ; intervals=22 ; ...
$ cd verify2 && python3 reg1.py 5 0.45 0.5 1.005 chunk.log && tail -1 chunk.log
RESULT C=5 q in [0.45,0.5) ratio=1.005 dratio=1.03: ALL VERIFIED ; intervals=22 ; boxes=154 ; r0 in [11,12] ; ...
```

The remaining scripts in `checks/` are sanity tests and floating point explorations; the paper says at each place
that they are not part of a proof. Not every exploratory computation mentioned in the paper has a log; where
none exists the paper says so.

## Use of AI

Generative AI tools were used substantially in developing the proofs, in writing the verification code and in
drafting the text; the internal consistency checks of the manuscript were also AI-assisted. The author takes
responsibility for the content.

## How to cite

Sen Han, *Non-trivial multiply intersecting families under the p-biased measure: Tokushige's conjecture, the
threshold above 1/2, and t-intersecting families*, draft, version 1 (28 December 2026),
Zenodo, https://doi.org/10.5281/zenodo.25719939. Repository: https://github.com/Sen-Han-Research/brace-daykin-threshold.

## License

No license has been chosen yet. Until one is added, all rights are reserved by the author.
