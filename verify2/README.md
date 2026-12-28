# verify2 — second implementation of the box loops of Section 6

An implementation of the numerical Propositions 6.8 (Regime I) and 6.9 (Regime II) of the paper, written from the
mathematical statements of Section 6 (Lemma 6.1, the options of Lemma 6.3, the lemmas on z(c), large blocks, small
matching number and tail monotonicity, and the bounds stated before Proposition 6.9). It shares no code with
`src/mycheck.py`, `src/mycheckF.py`, `src/reg2D.py`.

## What it certifies

| statement | range | result |
|---|---|---|
| Prop. 6.8, C = 5 | q in [fl(0.0003), 1/2), all r ≥ 5/q, all 1 ≤ D ≤ r, ⌈D/2⌉ ≤ E ≤ D | all verified: 978 q-intervals, 80,382 boxes, r0 in [11, 16502], least margin 0.362763 |
| Prop. 6.8, C = 4.875 | q in [fl(0.00055), fl(0.4875)) | all verified: 1142 q-intervals, 87,721 boxes, least margin 0.206455 |
| Prop. 6.9, (C, q0, η0, ξT) = (5, fl(3e-4), fl(0.1), fl(3.6)) | conditions (1), (2), (3) | all verified: 361 boxes, largest right side of (6.5) −0.028634 |
| Prop. 6.9, (4.8125, fl(1e-4), fl(0.1), fl(3.6)) | (1), (2), (3) | all verified: 719 boxes, −0.002599 |
| the same with C = 4.875, q0 = fl(1e-4) | (1), (2), (3) | all verified: 719 boxes, −0.042032 |

fl(x) is the double nearest to x. The two C = 5 items share the end point fl(0.0003) exactly. Not covered: the hand
proofs of the lemmas of Section 6, the case q = 1/2, and the first two (superseded) parameter sets of Prop. 6.9.

## Design

Each program has an untrusted floating point search, which only proposes one loss option and one gain option per
depth j (Regime I) or per cell (Regime II), and a small trusted part that re-checks the admissibility of every
proposed option in integer / exact rational arithmetic and evaluates the bounds with outward rounding. A wrong
proposal can only make a box fail.

**Regime I** (`reg1.py`, kernel `rig.py`). q-intervals [q1, q2) with double end points (exact rationals);
r0 = ⌊C/q2⌋ + 1 in `fractions`. Tables valid on the whole interval: upper bounds of α_a (certified by the sign of
p + q x^a − x, evaluated upward), of their logarithms and of ζ_a; D_T = least D satisfying the hypothesis of the
large-blocks lemma with these bounds; D-boxes [D1, D2] (D1 = D2 for D ≤ 40, ratio ≤ 1.03 above) up to D_T − 1, with
e_j replaced by min(j, D2). Options used: (LA'), (LB) for the loss; (G0), (GA'), (GB) for the gain. A box is
accepted iff the outward-rounded sum of the losses over j ≤ r0 exceeds that of the gains, and at depth r0 + 1 some
gain bound with exponent D2 is at most some loss bound (tail lemma).
Arithmetic: binary64, round to nearest, each of + − × ÷ followed by one `nextafter` step in the safe direction.
exp is not taken from libm: e^x = e^{−k/64} e^r with a table of interval enclosures of e^{−k/64} (mpmath.iv, 120
bits) and Taylor bounds of degree 6 / 7 with an a-priori error bound. Logarithms from libm are candidates only and are
accepted after a certified exp test. Sums use `math.fsum` plus one outward step. There is no acceptance threshold
other than positivity of the certified margin.

**Regime II** (`reg2.py`). All trusted arithmetic is mpmath.iv at 100 bits on exact rationals. Upper bounds of
z(c): x < 1 with a certified sign of e^{−c(1−x)} − x. Cells of length 1/128. One box per ξ-interval:
ξ in [ξ−, ξ+], η in [max(η0, ξ−/2), ξ+], ξ+/ξ− ≤ 1.01 (1.005 for q0 = 1e-4); this suffices because the bounds depend
on a box only through ξ−, ξ+ and η+. The trusted part checks the admissibility conditions of the options (A', y),
(B, y1, y2), (0) as written in the paper, evaluates the right side of (cells) and the tail condition in interval
arithmetic and accepts iff the upper end point is negative, respectively the lower end point of the slack is
non-negative. Conditions (1) and (2) are evaluated in interval arithmetic.

Trusted base: IEEE double + − × ÷, `floor`, `numpy.nextafter`, `math.fsum`, mpmath.iv, Python integers and fractions,
and the trusted parts of the programs (`rig.py`; the functions `tables`, `tw_first`, `_loss`, `_gain`, `verify_*`
of `reg1.py`; the checking part of `reg2.py`).

## Commands

Python 3.13, mpmath 1.3.0, numpy. From this folder:

```
./run_reg1.sh              # Regime I, nine runs, two processes; resumable; about 8 minutes of CPU
rm -f logs/R2_*.log        # the Regime II logs are appended, so remove the old ones first
./run_reg2.sh              # Regime II, three runs; about 3 minutes
python3 check_logs.py      # tiling of the q-ranges, r0 recomputed; prints two summary lines
python3 crosscheck.py      # six boxes re-evaluated with 40 digits (sanity test)
```

Single runs: `python3 reg1.py C qlo qhi ratio logfile [dratio]`, `python3 reg2.py C q0 eta0 xiT ratio logfile [1/Delta] [sub]`.
The table of exp enclosures (`exptab.npz`) is built on the first run.

Expected: every log in `logs/` ends with a line `RESULT ... ALL VERIFIED`, and `check_logs.py` prints

```
C=5: tiles [0.0003,0.5) ; q-intervals=978 ; boxes=80382 ; r0 in [11,16502] ; least margin=0.362763 ; least margin/E1=0.181382 : CONTIGUOUS, ALL VERIFIED
C=4.875: tiles [0.00055,0.4875) ; q-intervals=1142 ; boxes=87721 ; r0 in [11,8776] ; least margin=0.206455 ; least margin/E1=0.057999 : CONTIGUOUS, ALL VERIFIED
```

## Logs

`logs/R1_5_*.log`, `logs/R1_4875_*.log` (Regime I: one `ok` line per q-interval, one `RESULT` line),
`logs/R2_5_q3e-4.log`, `logs/R2_4.8125.log`, `logs/R2_4.875.log` (Regime II: `PARAM`, `COND1`, `COND2`, one line per
box, `RESULT`), `logs/check_logs.out`, `logs/crosscheck.log`.

Smallest margins: Regime I, C = 5: 0.362763 (q in [0.33272, 0.33438), r0 = 15, D = 4); C = 4.875: 0.206455
(q in [0.32452, 0.32614), r0 = 15, D = 4). Regime II: see the table above; least tail slack 0.0976–0.0978.
The grids differ from those of `src/mycheckF.py` and `src/reg2D.py`, so the margins of the two implementations
agree only approximately (0.3628 / 0.353; 0.2065 / 0.1925; −0.0286 / −0.0278; −0.0026 / −0.0027).
