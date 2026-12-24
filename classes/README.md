# Handoff (2026-12-24, updated night) -- read this first

**Goal.** Classify 4-number 24 puzzles by their whole solution set up to relabeling (definition fixed, see below).
Current sub-goal: prove the division-free count, **2,079 classes**, then carry the method to division.

**Division-free status.**
- Two smallest numbers <= 600: done (exact search + `shared.cpp` curve check).
- Three numbers >= 601 (a >= 1, b,c,d >= 601): every candidate set is solvable (witness) or proven impossible
  (`nd_prior6.txt` + `nd_curve.txt`: 368 last undecided sets proved impossible by `curve.py`/`squeeze.py`/hand).
- "Never alone": all 86 solvable sets not known to occur alone are proved never alone by `gaps.py` (6 s, `nd_gaps.txt`),
  independently of `radical.py`/`satur.py`/`split.py`. Controls: 0 of the 492 sets known to occur alone were proved
  (`ctl/gaps_alone.out`: 415 explicit families, 77 undecided). The three hardest pairs also have a hand proof (below).
- **So the count 2,079 is proven** as a computer-assisted proof. Not yet independently re-proved: 228 of the 368 sets of
  `nd_curve.txt` (`gaps.py` re-proves 140 at 0.8 s each and contradicts none). `split.py` is no longer needed.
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

**Division pairs (session 2026-12-24, night).** The 2,466 formula pairs of `c_open4.txt`: does any solution in positive
integers exist? Status in `div_status.txt` (`python3 divstatus.py` recombines all `div_gaps*.txt`):
**1,837 impossible, 4 solvable (new witnesses, b = 1), 625 open** (406 with all four slots open, 219 partly settled).
- `bounded2.cpp` (`./bounded2 M pairs THREADS`): exact search for solutions with any two numbers <= M; fixes a gap in
  `bounded.cpp` (shared lines: only a few points were tried, zero denominators could hide valid ones). M = 600: none of
  the 2,466 has one (it re-finds all 36 of `big_witnesses.txt`). **So every solution has three numbers >= 601**, the
  same cutoff as division-free; a pair splits into four slots (which number may be small, bound 1).
- `gaps.py IN OUT W SECONDS any [B]`: any-division mode. No coverage rule; formula = num - 24*den = 0 with den != 0
  (denominators carried in the state, a case forcing one to zero is dead); `family` leaves are turned into exact
  witnesses. Slot x = all four >= 601 (shared by the four slots: if open, no slot can be proved, so hard pairs test it
  first). New moves (all exhaustive, each passed the controls): gcd split for x*A + y*B = 0 (`GCDP`), sign split on a
  linear coefficient form Q = 0 | k | -k (`LINP`), discriminant squeeze for an equation in two variables quadratic in
  one (`QMAX`; refuses non-square leading coefficients, which can be Pell-type; brute-force test: 5,338 curves, 0
  violations), univariate factors with no integer root dropped. One process per job (FLINT aborts on out-of-memory;
  a died job is undecided).
- Controls (`ctl_div.py make|check`): `ctl/div601.txt` 1,500 pairs with a known solution with three numbers >= 601 (its
  slot must never be proved), `ctl/div1.txt` 1,500 with a known solution anywhere. Every pass: 0 false proofs.
- `divrun.sh CTL_SECONDS SECONDS TAG`: one pass (controls, slot x of `div_hard_next.txt`, then single slots, then
  `divstatus.py`). Overnight run `divnight` = `divrun.sh 10 60 5`: check its log for FALSE PROOFS first, then the counts.

**NEXT (division).** Sampling the open pairs (`divfeat.py`: simplify slot x, classify what is left) showed:
1. *Top form factors* (657 of 695 hard pairs then): e.g. (24a-d)(a-24d) = d, (cd-a)(cd-24a) = -24c. Product of two
   large factors equals something small, so one factor is small: growth (tropical) split on which factor is small, with
   explicit bounds. Biggest expected win, not built.
2. *Linear in a variable with a non-unit constant coefficient* (552a = 24cd - 24c - d): substitute into the constraints
   multiplied by the coefficient (b = cd - 24a becomes 23b = -cd + 24c + d < 0). Small change.
3. *Two equations left* (51): eliminate (resultant) to one equation, then squeeze.
4. More time helps little: most cases that time out at 1 s also time out at 4 s. Then triples, exact sets, C++ port.

**Lean.** `lean24/` (Lean 4 + Mathlib; `~/.elan/bin` on PATH; `.lake/` is not in git, `lake exe cache get` restores it).
`leanexp.py IN OUT.lean` replays gaps.py proofs step by step (subst, mul_eq_zero, rcases case splits, sign proofs by
shifting to L + (y : ℕ) and `positivity`, coverage by `linear_combination`), so Lean checks every step. `leanall.sh`
exports and checks all of `nd_gaps.txt`: **82 of 86 never-alone rules proved in Lean** (`Lean24/NoDiv/Gaps0-3.lean`, 0
errors, no sorry; `Audit.lean` prints axioms: only propext, Classical.choice, Quot.sound). It switches off the new moves.
Next for Lean: (1) the 4 left use the divisibility move `(u) | r`: export now added (the 4 compile alone); a full
`./leanall.sh` (regenerate all 86, check two files at a time, axiom audit -> `runs/lean_audit.out`) was running at
handoff: confirm "theorems 86, standard axioms only 86, sorry 0", then commit the regenerated `Lean24/NoDiv/*.lean`;
(2) export division-free impossibility proofs from `prove.cpp` / `big.cpp` and the curve/squeeze proofs (squeeze:
"strictly between consecutive squares" lemma, then finitely many values by `decide`/`norm_num`); (3) the small-number
search (two numbers <= 600) is too large for the kernel: needs a certificate format or a verified checker;
(4) a top-level theorem stating the count 2,079 from the pieces.

**Division-free leftovers.** More `gaps.py` time on the 228 impossible sets not re-proved; the 20 classes still "open"
(finite or infinite?) in `nd_classes.txt`, perhaps Pell-type; the 30 classes whose minimum is only an upper bound ("<=");
Lean certificates from the `gaps.py` case splits.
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
