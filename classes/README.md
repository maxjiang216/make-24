# Handoff (2026-12-24, updated morning) -- read this first

**Goal.** Classify 4-number 24 puzzles by their whole solution set up to relabeling (definition fixed, see below).
Current sub-goal: prove the division-free count, **2,079 classes**, then carry the method to division.

**Division-free status.**
- Two smallest numbers <= 600: done (exact search + `shared.cpp` curve check).
- Three numbers >= 601 (a >= 1, b,c,d >= 601): every candidate set is solvable (witness) or proven impossible
  (`nd_prior6.txt` + `nd_curve.txt`: 368 last undecided sets proved impossible by `curve.py`/`squeeze.py`/hand).
- "Never alone": all 86 solvable sets not known to occur alone are proved never alone by `gaps.py` (6 s, `nd_gaps.txt`),
  independently of `radical.py`/`satur.py`/`split.py`. Controls: 0 of the 492 sets known to occur alone were proved
  (`ctl/gaps_alone.out`: 415 explicit families, 77 undecided). The three hardest pairs also have a hand proof (below).
- **So the count 2,079 is proven** as a computer-assisted proof. `split.py` is no longer needed.
- **All impossibility claims independently re-proved** (2026-12-24, `gaps3.py`, exact): the 3,503 minimal impossible
  sets of the level search of `big.cpp` (`python3 ndmin.py` rebuilds them from `nd_prior6.txt`; counts match: 32
  singles, 1,700 pairs, then 1,736 triples and 35 of size 4) by `nd_min.sh` -> `nd_min_proved.txt`, 2 min; the 368
  sets of `nd_curve.txt` by `nd_reprove.sh` -> `nd_reproved.txt`, 9 min. Control: 0 of the 492 sets known to occur
  alone were "proved". Still resting on one program only: the solvable side is witnesses (checkable), the
  "never alone" rules for the other sets (`apply.py`/`imply.cpp`, 86 by `gaps.py` + Lean).
- `nd_classes.txt`: every class with finite/infinite/open status and smallest known maximum (`minimal.cpp`).
  `infinite.py` turns families of `gaps.py` into proofs of infinitude (`nd_infinite.txt`).

**Machine limits (the laptop froze once).** 20 CPUs, 15 GB RAM, 2 GB swap. Run heavy jobs as
`run-exp NAME systemd-run --user --scope -p MemoryMax=4G -p CPUQuota=800% nice -n 19 CMD`, at most 8 workers,
`WORKER_MB=400` per worker; `gb` aborts big bases (`GB_MAXT`, `GB_MAXBITS`) and reports "fail" (= undecided).
Python env: `classes/.venv` (sympy, numpy, scipy, python-flint). perf is enabled (paranoid=1, until reboot).

**Tools (all exact).** `gb.cpp`+`cgb.py`: C++ Buchberger (port of sympy, oracle-tested 472 systems, 0 mismatches).
`fastsys.py`: integer evaluation + FLINT roots. `mcwit.py`: exact witness generator (86 sets in 9 s).
`curve.py`: projection + strips/wedges + line roots. `squeeze.py`: discriminant squeeze (Runge), linear
divisibility. `radical.py`, `satur.py`: rule proofs. `split.py`: recursive case splits (factor, divisor,
coprime, linear divisibility, pseudo-remainder, positivity).

**Division pairs (2026-12-24, after midnight).** The 2,466 formula pairs of `c_open4.txt`: does any solution in
positive integers exist? `div_status.txt` (`python3 divstatus.py`): **2,403 impossible, 12 solvable, 51 open**
(at midnight: 1,837 / 4 / 625). All 12 witnesses re-checked with exact fractions. Every solution of a pair has three
numbers >= 601 (`bounded2.cpp`), so a pair is impossible when its four slots are proved.
- `lpdead.py`: a case is dead if multipliers of its equations and side conditions sum to <= -1 coefficientwise in the
  shifted variables (an LP proposes, exact rationals verify). This is what made the difference.
- `gaps2.py` = `gaps.py` + that test + sign splits on factors of weighted top forms. `gaps3.py` = `gaps2.py` + residue
  check, binary forms with no rational root, elimination between two equations linear in one variable, enumeration of a
  variable the LP bounds; `IMP=1` uses it for "no solution" of division-free sets.
- Controls every pass (`ctl/div601.txt`, `ctl/div1.txt`, 1,500 known-solvable pairs each): 0 false proofs.
- Runs: `divrun2.sh 10 20 6`, `divrun3.sh 10 120 7` (gaps2), `divrun3.sh 5 60 8` (gaps3; same file name, the script
  was regenerated to call gaps3). The old `divnight` run was stopped as obsolete.

**NEXT (division).** The 51 open: mostly surfaces in 3-4 variables with no useful factorisation
(e.g. `1053`, `1097`, `181/*`, `183/*`, `51/*`); perhaps Pell-type families or missing modular/descent moves. Try:
longer `gaps3.py` runs, a bigger witness search on these 51, two-level eliminations, then triples and exact sets.

**Lean.** `lean24/` (Lean 4 + Mathlib; `~/.elan/bin` on PATH; `.lake/` is not in git, `lake exe cache get` restores it).
`leanexp.py IN OUT.lean` replays gaps.py proofs step by step (subst, mul_eq_zero, rcases case splits, sign proofs by
shifting to L + (y : ℕ) and `positivity`, coverage by `linear_combination`), so Lean checks every step. `leanall.sh`
exports and checks all of `nd_gaps.txt`: **all 86 never-alone rules proved in Lean** (`Lean24/NoDiv/Gaps0-3.lean`, 0
errors, no sorry; `Audit.lean` prints axioms: all 86 use only propext, Classical.choice, Quot.sound). It switches off the
new moves and uses the divisibility move `(u) | r`.

**Lean for impossibility (division pairs and division-free sets).** `leanlp.py IN OUT.lean` replays `gaps3.py` proofs;
`leanlp_all.py OUTDIR [CHUNK WORKERS SECONDS]` exports in bulk (`LIST=file`: only those pair/slot lines;
`SETS=files`: division-free sets, region a >= 1, b,c,d >= 601). Lemmas in `Lean24/Div/Base.lean`, `Base2.lean`;
example `Div/Pilot2.lean`. Bulk output (`Div/Gen*`) is not in git: regenerate. `python lc.py Gen GenND ...` checks it,
each `lean` run in a 9 GB scope, splitting failing files; a theorem counts only with exactly propext,
Classical.choice, Quot.sound; verified names go to `runs/lean_verified.txt` (resumable).
Verified at handoff: **2374 division pairs in all four slots** (of 2,403 proved impossible; 9576 slot theorems)
and **3537 of 3,871 division-free impossible sets**. A pair also needs `bounded2` (two numbers <= 600), not in Lean.
**Running at handoff:** `run-exp leanfinal ./leanfinal.sh` (rest of `GenND`, then re-export of failed or timed-out
sets to `GenND2` and check). Check `grep TOTAL runs/leanfinal.log`, then update the counts above.
Unchecked: why some theorems still fail (`Gen2` 10 of 170, `Gen3` 12 of 12 hardest ones). Never run two Lean checks
at once: three were OOM-killed by their own caps (huge case-enumeration proofs add up across a file).
Exporter does not do the `gcd` / `squeeze` moves; residue checks above 2,000 cases are skipped.

Next for Lean: (1) finish / fix the failures above; (2) the small-number searches (`bounded2`, `shared.cpp`) are too
large for the kernel: certificate format or verified checker; (3) a top-level theorem stating the count 2,079 from
the pieces (never-alone rules from `apply.py`/`imply.cpp` beyond the 86 are not in Lean).

**Division-free leftovers.** The 20 classes still "open" (finite or infinite?) in `nd_classes.txt`, perhaps
Pell-type; the 30 classes whose minimum is only an upper bound ("<=").
Notes on literature are at the end of this file.

## The last three pairs, by hand (`hard3_check.py` checks the algebra and brute-forces b,d <= 2600)

Claim: with a >= 1 and b,c,d >= 601, the pairs [24 383], [24 910], [24 593] never occur alone.
Formula 24 is (d-c)b + a = 24. Put x = c-d, so a = 24 + xb; a >= 1 forces x >= 0.
If x = 0 then a = 24, c = d, and formula 72, (c-d)b + a = 24, also holds. Now let x >= 1.

- **383**, d(c-a) - b = 24: becomes b(xd+1) = d^2 + (x-24)d - 24. Multiplying by x^2 and using xd = -1 mod (xd+1):
  xd+1 divides (x-1)(25x+1). If x >= 2, write m(xd+1) = (x-1)(25x+1) with m >= 1; mod x this gives m = -1, so
  m >= x-1 and xd+1 <= 25x+1, i.e. d <= 25, impossible. So x = 1, b = d-24, a = d, c = d+1, and formula 502,
  (d-c)(b-a) = 24, also holds.
- **910**, (c-b)a - d = 24: y = c-b >= 1 and b(xy-1) = 24 - x - 23y <= 0, so xy = 1. Then a = b+24, c = b+1,
  d = b, and 502 also holds.
- **593**, (b-d)a - c = 24: y = b-d >= 1 and b(xy-1) = 24 + x - 25y. If xy >= 2 the right side is at most xy-1,
  so b <= 1, impossible. So xy = 1, a = b+24, c = b, d = b-1, and 502 also holds.

The rules given to `split.py` for these pairs were false as stated (each missed one of the two families x = 0, x = 1),
so it could never have proved them. A correct rule for all three is "72 or 502".

# Classes of 24 puzzles

Two 4-number sets are equivalent iff one relabeling of a,b,c,d maps the full
solution set of one onto the full solution set of the other. Solutions are
expressions using a,b,c,d once each with + - * /, identified when equal as
rational functions (1170 of them).

- `gen.py` writes `f.txt`: the 1170 functions and the action of S4 on them.
- `en3.cpp`: `./en3 M C0 THREADS`. For all a<=b<=M (two smallest numbers), solves
  for c,d wherever two solution equations cross, and also tries all c<=C0.
  Writes `classes3_M.txt`: `example |hits| solutions`. The labels in the
  solutions are canonical and need not follow the example's printed order.

## Runs

- `classes600`: `./en3 600 300 14`, finished 2026-12-23: 87958 classes, containing every class from
  the two earlier runs (lower bound). Not saturated: jumps at b=576, 577 and 600. Check the `b<=N:total(+new)`
  line: at which b do new classes stop? Earlier M=110 run gave 68731 classes;
  union with the c<=300 sweep gave 72179 (a lower bound).

## Exhaustion plan (pair checklist)

A class with 2+ solutions needs every pair of its formulas to be jointly solvable.
There are 31125 pairs up to relabeling. All results below use exact arithmetic.

- 15606 have a witness in `classes3_110.txt` / `classes.txt`.
- `cert.cpp` (GMP rationals): `./cert 111 THREADS 1 classes3_110.txt classes.txt`
  - 8413 impossible: certificate that no solution has all numbers >= 1.
  - 2175 bounded: 4 certificates that no solution has three numbers >= 111.
  - 4931 open (`c_open.txt`).
- `bounded.cpp`: `./bounded 110 c_bounded.txt` solves the bounded pairs completely
  (integer square roots, divisors): none of the 2175 has a solution.
- `certs.txt`: one certificate per line: f g, lo[4], then 32 integers = coefficients of the
  multilinear multipliers u, v in t, where x_i = lo_i(1+t_i). Intended input for Lean.
- `spread.py`: empirical bounded numbers/differences for each of the 93 formulas.

`en3.cpp` still uses long double to guess roots, but checks every hit exactly: it can miss
a witness, never invent one. No impossibility claim depends on it.

### Status after the divisibility pass

`./bounded 400 c_open.txt` found solutions for 36 of the 4931 open pairs
(`big_witnesses.txt`: four numbers, then the pair, in label order a b c d).
`split.cpp` (`./split 111 THREADS SECONDS pairs`) closed 2265 of the other 4895, using x | 24
when f = x*(integer polynomial) and case splits on one bounded number. It relies on
`./bounded 110 c_open.txt` having found no solution for any of the 4931.

15642 can occur + 12853 impossible + 2630 open (`c_open2.txt`) = 31125.
In `c_open2.txt` column 3: 0 = no number known bounded, 3 = one bounded but not closed.

Next: cluster substitution (x, x+k, y, y+m) on `c_open2.txt`, using integer gaps
(d>c means d>=c+1); add `classes3_600.txt` witnesses; then triples. Lean last, once a
proof is claimed.

### After merging the 600 run (`merge.py`)

No class found contains a pair marked impossible. 136 more open pairs got witnesses:
15778 can occur + 12853 impossible + 2494 open (`c_open3.txt`) = 31125.
Next step works on `c_open3.txt`.

### Fast search (`en4.cpp`)

`./en4 BLO BHI THREADS SCAN` replaces `en3` for classes with >= 2 solutions (the 88 single
ones are known). Drops formulas that cannot reach 24 for the given a,b, tests crossings with
SIMD, verifies hits exactly. Matches `en3` class for class on 1..110 and 1..600 (`cmp.py`).
`growth.py` merges ranges. `nodiv.py`: same questions without division.

### SIMD search (`en5.cpp`), no-division proof, prior art

- `en5` = `en4` with AVX2 crossings and a 32-bit test of surviving curves at each hit. Same classes as `en4` on
  1..110, 598..600 and 1..600; 1..600 takes 8.7 s with 16 threads (en4: 27.8 s).
- `prove.cpp`: exact branching prover. All 25 open no-division pairs proven impossible, so all
  1896 are settled (1038 solvable, 858 impossible).
- `big.cpp`: no-division sets with three numbers >= 601, built up by size. NOT finished: two
  runs hit their time limit before completing the pair level.
- Probing b near multiples of 576 (`probe/`) gave 1545 classes beyond the 94412: total >= 95957.
- Prior art: B. Cohen, arXiv:2602.18522 (93 non-isomorphic, 1170 non-identical expressions for
  n=4); OEIS A140606; github.com/auntyellow/24. None found that classifies number sets by
  their whole solution set.

### No-division: large region (three numbers >= 601)

- `shared.cpp`: every integer point on shared curves with a<=b<=600 lies in one of the 2079 known
  classes (1378672 points, 24312 infinite lines). So any missing class needs three numbers >= 601.
- `big.cpp` + `prove.cpp`: singles 32 impossible / 41 solvable; pairs 1700 impossible / 486
  solvable / 0 undecided (`nd_prior.txt`). Run `ndtriples` (2026-12-23) does the triples:
  look at the `size 3` line, results in `big_601.txt`.
Run `ndlevels`: triples left undecided by `ndtriples` (560 of 2454; 1532 impossible, 362 solvable) and all larger sizes; see the per-size lines.

### Implications ("does S ever appear alone?"), region three numbers >= 601

- `ndlevels` result (`nd_prior4.txt`): survivors die out at size 8. Undecided: 537 triples, 123 of
  size 4, 13 of size 5; sizes 1, 2, 6, 7 fully settled.
- `closure.py`: from known points, writes `nd_alone.txt` (492 sets that occur exactly) and
  `nd_guess.txt` (665 guessed rules "S | forced formulas"). 11 more sets are closed but never
  seen alone (3 pairs, 8 of size 4).
- `imply.cpp`: proves a rule by showing S with h>=25 and S with h<=23 impossible. Control: 60 false
  rules, 0 proved. Pair rules: 68 of 118 proved, 50 undecided (`nd_imply2.txt`).
- `modp.cpp`: finite-field test, evidence only. Of 673 undecided sets, 22 have no points mod 31 or 37.
- `ndwit 2001 60000 16 40 1 60` found no solution set not already known.

Prover now simplifies before searching: 90 of 118 pair rules proved (`nd_imply2.txt`). Run `ndlevels2` redoes
the undecided sets of `nd_prior4.txt` with it; compare its per-size lines with `ndlevels`.

Case order changed in `big.cpp` (cheap attempts on every ordering before any deep search): 104 of 118 pair
rules proved. Run `ndnext` (`next.sh`) waits for `ndlevels2`, retries the last 14 rules (`nd_last14.out`) and then
the undecided sets again (per-size lines in its log).

`apply.py RESULT RULES...` applies proven pair rules (all relabelings) to every surviving set. On
`nd_prior5.txt` (from `ndlevels2`): 1567 surviving sets of size >= 2, 492 occur alone, 627 proved never alone,
448 left (`nd_left.txt`: 86 solvable, 362 undecided). Closing those finishes the >= 601 region.

### Exact curve solver (`curve.py`, needs sympy; venv in the scratch folder)

Lex Groebner basis projects a system to a curve F(x,y)=0 in two variables (all six pairs tried). The region is
covered by strips around bounded linear combinations (e.g. 2c-d), finitely many lines, and wedges where F has a
proven constant sign (coefficient check after shifting, with (1+u+w)^k). Integer roots on each line are exact,
points are lifted to all four numbers and checked. Controls: hand-proved triple 25 930 1060 impossible; 12
solvable triples all report "family". On 12 sample undecided triples: 9 impossible, 3 undecided (curves with a
repeated top factor such as cd(2c-d)^2, where the gap grows like sqrt(c)). Run `ndcurve` (`curve_all.sh`) does
all of `nd_und.txt`.
Line components of the curve are settled by adding the line and solving again (other projection pairs).
`nd_curve.txt` after both passes: 227 impossible, 120 undecided (96 with no sign certificate in any pair, mostly
repeated top factors; 24 where the added line is not settled). Controls unchanged.

`slice.py IN OUT TMAX workers` (witness search, not a proof): fixes one number at a time (a, b or c up to TMAX) and
finds every integer solution of the rest exactly, however large. Control: 12/12 solvable triples found. The 120
undecided sets of `nd_curve.txt`: no solution with a, b or c <= 3000 (d alone not fixed).
Next for the proof: discriminant squeeze. Final relation quadratic in one variable, discriminant
Delta(w) = P(w)^2 + R(w), deg R < deg P: if R != 0, Delta is strictly between consecutive squares for large w,
which bounds w; the rest is this slice search with a proven range.

### Discriminant squeeze (`squeeze.py IN OUT workers [WMAX]`)

Algorithm, per set and projection pair (X,Y), for every irreducible factor f of the eliminated curve:
1. If f is quadratic in one variable v: Delta(w) = B^2-4AC must be a square. Exact polynomial square root
   N^2*Delta = Q^2 + R (deg R < deg Q). Find W0 (doubling) with R(W0+u), Q(W0+u) and 2Q+-1-|R| all of one
   strict coefficient sign: then Delta is strictly between consecutive squares for w >= W0.
   Negative leading coefficient: Delta < 0 for w >= W0.
2. If f is linear in v, v = -C/A: pseudo-remainder r of C by A; A(w) | r(w), and 0 < |r| < |A| for w >= W0.
3. Every w below W0 (and every root of the leading coefficient) is solved exactly with isqrt; points are lifted
   to all four numbers and checked.
Results: the 120 undecided sets -> 116 impossible, 4 undecided. Controls: worked example impossible (W0=601); the
12 solvable triples never reported impossible; on the 227 sets curve.py proved impossible: 221 impossible, 6
undecided, 0 solvable. `nd_curve.txt` now: 343 impossible, 4 undecided. The 4 left are curves with a graph
component (here d = c from (d-c)(a-1)=0): next step substitutes such components and recurses.
Last 4 (by hand, checked by script): first two formulas differ by (a-1)(c-d) or (a-1)(b-c).
a=1: (c-1)(d-1)=1 or -47, or d=c+25+49/(c-1), d=c+25+1/(c-1): impossible for c>=601.
d=c (resp. b=c): c^2 - a(a+1)c + K = 0 with K = 24a-24, 24a+24, -24a-24, 24-24a; Delta = (a^2+a)^2 - 4K is
strictly between consecutive squares for a >= 46..49; below that the square cases give c <= 108. All impossible.
nd_curve.txt: 347/347 impossible.
21 further undecided sets of nd_prior6 (left out of nd_left because rules made them never-alone): curve.py proves
all 21 impossible (squeeze.py 19). Every candidate set in the >= 601 region is now solvable (with witness) or
proven impossible: the satisfiable subsets of the 266 division-free formulas there are fully known.

`mcwit.py IN OUT TMAX workers`: exact witness generation for the 86 solvable sets of nd_left (Monte Carlo for
"never alone", evidence only). Partial run (37 sets, 115 s): every set has a common extra formula at all
witnesses (12 to 800 witnesses), none occurs alone. Run `ndmc` does all 86 -> nd_mc.txt.
Fast versions: `fastsys.py` (integer term tables + python-flint exact integer roots); `mcwit.py` rewritten on it:
all 86 sets in 8.7 s (old: 37 sets in 115 s), same rules on the 37 overlap. Result `nd_mc.txt`: 78 sets with a
common extra at every witness, 8 (size 4, two product formulas) with a 2-formula either/or cover, none alone.
`radical.py`: Rabinowitsch radical-membership proof (1 in <S-24, 1-y(h-24)> => S => h over C, hence over Z).
`nd_radical.txt`: 30 of 86 rules proved exactly; 56 fail over C (a complex component without h; next: split
components, drop those with no integer points in the region by squeeze, test the rest). Control: 86 false rules,
0 proved.

### Literature notes (2026-12-23)
- Squeeze = elementary Runge's method. Beukers-Tengely, "An implementation of Runge's method" (arXiv math/0512418):
  algorithm over Q, no Puiseux series. Levin, "Variations on a theme of Runge" (arXiv 0805.1345); Walsh 1992
  (Acta Arith. 62) quantitative bounds. Runge applies when the curve has more than one branch at infinity
  (not all conjugate): exactly our "top form factors" cases.
- Genus 0 curves: Poulakis-Voskos (J. Symb. Comput. 2000, 2002) algorithms for integer points; Poulakis 2003 (Proc.
  AMS) criterion for infinitely many integer points (Siegel: genus 0 with <= 2 points at infinity).
- Implications: Nullstellensatz / radical membership, Rabinowitsch trick; disjunction = product. Certificates
  1 = sum g_i f_i can be checked by `linear_combination` in Lean.
- SMT nonlinear integer arithmetic (cvc5 incremental linearization, proofs reconstructable in Lean via lean-smt;
  Cimatti et al.): possible extra disprover for the division case.
- FCA attribute exploration with background knowledge (Borchmann, Ganter): theory of implication bases; infinite
  contexts handled only through exploration with an expert = our provers.
`satur.py`: rule S => h1 v .. v hk on the region via saturation J = <S-24> : (prod(hi-24))^inf (eliminate y from
<S-24, 1-y*prod>); J (= the points where S holds and the rule fails) is shown to have no integer point in the
region by squeeze.py / curve.py (squeeze.run now takes eqs). `nd_satur.txt`: 45 of the 56 proved; control: 86
false rules, 0 proved. Never-alone status of the 86: 75 proved (30 radical + 45 saturation); 11 left, all pairs
(J is a surface; the curve/squeeze provers need curves).

### Case splitter (`split.py IN OUT workers`)
Recursive exact case splits for rules S => h1 v .. (or impossibility when no h): factor split, divisor split,
coprime substitution (gcd | resultant), linear divisibility ((w-r) | F(w=r)), pseudo-remainder (u | prem, new
variable t, case lc = 0 kept), positivity leaf; leaves go to squeeze/curve; points mapped back and checked.
Saturation J = <eqs>:prod^inf recomputed at every node, factor by factor (distinct irreducible factors).
Groebner bases by `gb` (C++ port of sympy's Buchberger with Gebauer-Moeller criteria; `cgb.py` front end;
oracle test vs sympy: 472 systems, lex and grevlex, 0 mismatches). 8 of the 11 pairs proved (`nd_split.txt`):
never-alone status of the 86 is 83 proved, 3 open ([24 383], [24 910], [24 593]). Run `splitctl`
(`split_ctl.sh`): those 3 + controls (false rules, solvable sets).
