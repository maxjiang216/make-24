# Handoff (2026-12-24, updated: triples with division) -- read this first

**Goal.** Classify 4-number 24 puzzles by their whole solution set up to relabeling (definition fixed, see below).
Current sub-goal: prove the division-free count, **2,079 classes**, then carry the method to division.

**Update (2026-12-24, after the pairs). Triples with division: sizing, Monte Carlo, region split, triple LP.**
- **Size of the problem (`tricount.py`).** All 31,125 pair classes: 15,290 impossible, 15,835 solvable (15,778 +
  29 = 15,807 counted earlier; 28 not reconciled yet). Triples with all three pairs solvable: **2,119,214** (canonical);
  355,520 lie inside a known class; **1,763,694 unwitnessed** (1,737,255 with division; the 26,439 division-free ones
  are settled by the division-free classification). The 2,466 "division pairs" were only the hard ones: most of
  the 15,835 solvable pairs contain division too.
- **`mcdiv.cpp` (Monte Carlo witnesses, exact).** For each set: two coordinates fixed over V x V (V = 1..G,
  576k+-1, geometric to 10^6; all 6 choices), the other two from an exact quadratic (each h = num - 24 den is
  bilinear in them; int128, GMP fallback); every point checked by exact formula trees (division by zero anywhere =
  no), full solution set by a mod 2^61-1 filter + exact check. Python Fraction oracle: 300/300 sets agree.
  `./mcdiv mc_pairs_div.txt mc/p_G100.out mc/p_G100.sig 100 10 8`: all 14,797 solvable pairs containing division,
  56 s, 175,505 distinct solution sets. `mcan.py`: **237 new classes** (beyond the 95,957 known; `mc/p_G100.sig.new`;
  every one has second-smallest number > 600, consistent with `en5` being complete below), but only **197** open
  triples witnessed. So nearly all open triples are impossible and need proofs. (`mcan.py` reads `probe/*.txt`,
  which is gitignored: local only.)
- **Region split.** Small region (second-smallest number <= 600): enumerated by `en5` (exact for isolated
  crossings; shared curves only sampled: needs a `shared.cpp` with division). Large region (three numbers >= 601):
  level search by sets. `pairreg.py` (largest x2 over all witnesses per pair): case 1 (large witness) 7,979 pairs,
  case 3 (no large witness) 7,856. `certreg.cpp` (cert.cpp's exact LP certificate, per slot: x_k >= 1, others >= T):
  **4,118 of case 3 certified in all four slots** (no large solution), controls 0/7,979. `largegraph.py`: open
  triples still in the large-region graph **1,050,213** (1,039,675 with division) -> `mc/rest_large601.npy`.
  Cutoff can go higher: `en5` cost ~ M^2 (600: 9 s on 16 threads; 6,000 ~ 15 min; 20,000 ~ 3 h).
- **`certtri.cpp` (same LP certificate for k formulas).** Exact simplex profiled (perf): 95% GMP rational gcds.
  `CERTZ=1` = fraction-free integer simplex (common denominator, no gcds): 1.7x; `EARLY=1` stops at the first
  failed slot: 2.1x more (134 ms/triple/thread; all 1.05M ~ 5 h on 8 threads). Same answers as the original exact
  LP (md5-identical on 1,000 pairs, 100 triples). Default (float simplex + exact recheck of both outcomes) is
  correct but slower here (coefficients up to 601^4: most float bases fail the exact check). Use
  `CERTZ=1 EARLY=1 ./certtri 601 8 SETS OUT`.
- **Result on 5,000 random open triples (`mc/tri_s5000.cert`): LP kills only 1,954 (39%)**; controls 0/2,000
  (`mc/tri_ctl.cert`). No shared factors (all 1,170 h are irreducible). `realpts.py` (numeric, evidence only):
  **274/300 survivors have real curve points in the large region** (LP-killed: 8/150, likely poles). So most
  survivors cannot be killed by any positivity certificate: impossibility is arithmetic (integer points on curves,
  Siegel/Runge), as `curve.py`/`squeeze.py` did division-free, but those are sympy, too slow for ~640k triples.
- **NEXT (proposed, not started).** Along a branch to infinity some simple quantity stays bounded and integral
  (a small coordinate, d - 24c, an integral subexpression like d/(c-b) = 24 - a), so finitely many values; fix each
  and the curve becomes finitely many points (exact C++ solve). These invariants mostly belong to the PAIR: (1) per
  case-1 pair (~8k) compute its large-region branches at infinity and bounded integral invariants once; (2) per
  triple on that pair, substitute each value and solve exactly. Start with a sample: survivors grouped by pair, do a
  few invariants per pair cover the branches? Also: `shared.cpp` with division (small region), raise the cutoff,
  run `certtri` on all 1.05M (CERTZ EARLY) to strip the easy 39%, then "never alone" rules and the class count.
- Caveat for tools: the `diff` wrapper in this shell (rtk) reported "identical" for differing files; use md5sum/cmp.

**Update (late night, 2026-12-24). All 2,466 division pairs decided: 2,437 impossible, 29 solvable, 0 open.** Every
decision is a witness (`check_witnesses.py`) or a hand proof with a checker in `run_checks.sh` (all pass locally).
- **Elliptic curves (`hardec.py`, PARI/GP now installed, also in CI):** `530/781`, `530/782`, `531/782`: eliminate b ->
  smooth plane cubic a(24c-d)(a-24d) +- c^2 d = 0, rank 0 (2-descent bound 0 on an isogenous curve, L(E,1) != 0),
  #E(Q) = 4 = the 4 visible points, all with a zero coordinate.
- **User's integral ratio + gcd split:** `51/901`, `51/811` (`hard51div.py`: k = d/c = 24a-b, kgBC = 24(aB +- C), B | 24,
  positivity bounds the rest); `164/746` (`hard164_746.py`: t = |24-a|, M | g; a < 24 finite, a > 24 Vieta descent);
  `54/1049` (`hard54_1049.py`: m = 24a/d, u = d - bc, mdu = 576c and d > bc give mbu < 576); `182/1115`
  (`hard182_1115.py`: b = m^2 d/K, K | 24^3 m -> (qL - 24^3)(mL - 24^3) = 24^6).
- **`25/770` (`hard25_770.py`):** m = 24c - b >= 1 (b near the asymptote 24c), H = c^2 - k(24m-1)c + km^2 + 24m = 0 has
  two integral Vieta jumps on the exact solution set; minimal point forces min(b, m) small -> k <= 53 -> finite.
- **`183/730` (`hard183_730.py` + `conicdec.py`):** k = c/b <= 5 (AM-GM on d/b + c/a = 24), five conics; Pell form
  Y^2 - Disc X^2 = 96k^3, no orbit integral on the positive branch (periodic mod 48 Disc).
- **Witnesses:** `531/1031` (333506, 13872, 332929, 8004144), `531/1049` (7963200, 13825, 331776, 7963200), `165/747`
  (27672, 1330560, 1330562, 55392; family a = 24(x-1)(576x+1), ... in `hard165_747.py`). Found via gcd splits ->
  Pell conics with negative Vieta products.
- **`conicdec.py` (new, reusable):** exact decision of positive integer points on a conic with congruence conditions
  (hyperbola: unit orbits + period + exact sign tails; ellipse, parabola, split cases). Validated: 1000 random conics
  vs brute, 298 planted, Pell hard cases. Slow (pure Python period loop) only for big coefficients with m = 24.
- Every proof via a relaxation carries a positive control (24 -> T vs brute force); it caught degenerate cases once.
- Obsolete jobs stopped (`b3big`, `conwit3`, `gcdbrute1`; partial outputs not committed).
- **NEXT: division sets of size >= 3 and "never alone" (functional dependencies), as done division-free.**
  (1) Level search over sets containing division formulas: solvable pairs (29 + division-free ones) extend to triples;
  minimal impossible sets via the same machinery (`big.cpp`-style level search with witness pools, `gaps3.py`/hand
  for leftovers); expect few, since only 29 division pairs are solvable. (2) For each solvable set, prove which other
  formulas it forces ("never alone" rules, `gaps.py`-style), giving the exact solution-set classes with division.
  (3) Count the classes; (4) Lean. Also `intgcd.py` (automate integral ratio -> gcd split -> bound/conic via
  conicdec) is still worth building for the triple level.

**Update (night, 2026-12-24).** Division pairs: **13 open** (2,427 impossible, 26 solvable). User is thinking about the
long ones (25/770, 183/730, 165/747, the three genus-1 pairs, slot c of 51/811 and 51/901).
- **Hand (user's substitutions, checkers in CI):** `530/833` impossible (`hard833.py`: j = d-24, k = 24c-d, a = c^2/(jk-c),
  E = c^2+ac+aj^2+24aj-24acj, Vieta in c and j with a fixed, root has a < 1). `530/1049` impossible (`hard1049.py`:
  m = 24a/d = 24b-c, E = c^2+mc+md^2-24mcd, root gives d < 1). `531/1154` **solvable**: m = 24c/b = a-24d, n = d-24c give
  mb^2-576mnb-576n^2-24mn = 0 with 24 | mb; Vieta products negative (Pell type), m=1, n=24: (332929, 13848, 577, 13872).
- **Pattern:** two linear substitutions (u - s v - q, s in {1,24}, q in {0,24}) + eliminate one linear variable -> one
  equation E in 3 variables. Both Vieta products positive -> descent, root system finite/empty. Negative -> search small
  parameter for points, test dropped divisibility. `vieta.py` (automating this, both branches) is planned, not
  written yet. Test set: 27/770, 530/833, 530/1049 (proofs), 531/1154 (witness); controls ctl/div601.txt.
- **`bounded3.cpp`:** bounded2 without overflow (int128 + checked int256), no root cap, `M0` to extend a run. Controls: same
  as bounded2 on all 2,466 pairs at 600, finds all 917 control witnesses at 700. Speed ~ M^2: 10^4 in 135 s for 16 pairs
  (8 threads), 10^5 ~ 15 min/pair. Done: 10^4 on the 16 open, nothing (`div_b3_10000.txt`); bounded2 overflows past ~4000.
- **Bounds experiment (`bndexp.sh`, gaps3, `div_bnd_slots.txt`):** others >= 10^4 proves 51/811 b, 51/901 a b d
  (recorded). Others >= 10^5 (partial at handoff) also proves 51/811 a d and **54/1049 b** (its last slot): counts only
  after `b3big` (`queue3.sh`: bounded3 10^4 -> 10^5 on 51/811, 51/901, 54/1049, 182/1115 -> `div_b3_100000.txt`). If it
  finds nothing, add the 10^5 slot proofs to `div_gaps_hand.txt` (54/1049 then impossible).
- **Next (quick):** `531/1031`, `531/1049`: m = 24a/d as in 530/1049 (signs flip: descent or witness family);
  `164/746` (a < 24: 23 cases); genus-1 pairs need PARI/GP (`apt install pari-gp`, not installed, user not asked yet).

**Update (late evening, 2026-12-24).** Division pairs: **16 open** (2,425 impossible, 25 solvable; 33 at the last commit).
- **Found:** `conwit3` never searched (OpenBLAS reserved buffers for 20 threads under the 400 MB `RLIMIT_AS`, workers died
  at start; fixed with `OPENBLAS_NUM_THREADS=1`). `pell.py` crashed on parabolas, which `conwit` silently skipped (fixed:
  a parabola branch, sampled, `NPARA`). Both bugs only lost witnesses.
- **Witnesses (7 new):** `eqwit.py` (two variables equal or in ratio 2, 24, 1/2, 1/24: one equation in two unknowns,
  exact conic points) found `181/747`, `181/1003`, `181/1064`, `183/747`, `183/1003`, `167/747`, `167/1003`. `eqwit2.py`:
  one-parameter relations p = mq + k, mq^2 + k, mqr + k (k symbolic, conic per k), tested, not yet run on all.
- **Hand proofs (each with a checker, all in `run_checks.sh`/CI):** `hard35.py` (24d-1 | c^2+576, Jacobi), `hard182.py`
  (24b-1 | a^2+24, Jacobi), `hard158.py` (gcd split -> (1/al+1/de)(1/B+1/C)=1), `hard1118.py` (k=c/b, j=24a-b:
  jkb=24(j+k+b)), `hard1097.py` (k=d/c, m=24a/d: c=(m+k)/(mk-24)), `hard181.py` (k=c/b: conic, Vieta jumping),
  `hard37.py` (gcd split, 24AB ga de-(ga+de)(A+B)=576), `hard27.py` (k=d-c: Vieta jumping, b<=3). Most came from the
  user's observations: integral ratios (c/b = d - 24a), gcd splits of p/q +- r/s, ratio bounds of positive sums.
- **New tools:** `divred.py` (eliminate two linear variables: M | N; factor f = al x - be: Jacobi test or slice-finite),
  `gaps4.py` = gaps3 + JACOBI (variable modulus) + RATIO split + VIETA descent (just added, testing on 27/770, 181/530,
  25/770), `termsplit.py` (formula-level starts for gaps4: gcd rewrite, floor splits of positive terms, integral ratios),
  `gcdbrute.py` (all 6 gcd splits with derived divisibilities + coprime-aware residues; `--gaps` runs gaps4 on each).
  gaps4 with all bounds 1 proved `51/1053`, `183/1053`, `37/730` with gaps3 moves only (`div_gaps4_b1.txt`).
- **gaps4 is not validated** (controls stopped at user's request: validate each new proof by an independent check).
  Proofs using JACOBI/RATIO/VIETA need a recheck before they count; so far every recorded proof is a hand checker or gaps3 moves.
- **Bounds experiment:** raising 601 to 5,000 / 10^6 kills only 4 / 3 slots (51/1053, 183/1053, 182/1115): bigger
  brute force does not help much; the open pairs have real solutions at infinity.
- **Running at handoff:** `tsrun` (termsplit starts on the open pairs: gcd done, nothing; then intratio, gcd+floor) ->
  `div_ts_*.txt`. **Next:** (1) `gcdbrute.py --gaps 120 8 div_gcdbrute.txt` on all open pairs; (2) Vieta move results;
  (3) `25/770`: k = d - c gives a conic per k, none positive for k <= 3000; relaxed Vieta (X = kb) bounds c per k, a
  uniform argument is missing (maybe a third jump in k); (4) Lean: one generic lemma for the Jacobi proofs (Mathlib
  `jacobiSym`); (5) reorganize `classes/` into src/ scripts/ checks/ data/ (agreed, not done: runs write here).
- **CI:** `./run_checks.sh` (~1.5 min) runs on every PR touching `classes/`.

**Afternoon summary (division pairs).** 51 open this morning -> 33 open (2,415 impossible, 18 solvable).
Records of everything settled by hand or by the new tools: `div_gaps_hand.txt` (read by `divstatus.py`).
- Proofs: Lemma L (Jacobi symbols mod n = 24t - 1 type; `lemmaL_check.py`), Vieta descent (`hard530.py`, `hard45.py`),
  integrality + case split + bound (`hard164.py`, `hard1165.py`), constant resultant (`hard166.py`), hand Jacobi
  (`hard51_check.py`). All for all positive integers; none in Lean yet.
- Witnesses (often huge, from Pell/conic families): `conwit.py` + `pell.py` + `pellc.cpp`.
- Every open pair has an integer solution with zeros/negatives, so no fixed-modulus argument can work: proofs must
  use positivity (signs, sizes, descent, variable moduli).
- **Order split (user's idea), `orders.py`:** of the 75 weak orders of a,b,c,d, most die by coefficient signs;
  `165/747`, `167/747`, `167/1003` keep a single order. `ordrun.py` runs `gaps3` on each surviving order with order
  side conditions and lower bounds (smallest 1, others 601): tested on those three at handoff, result not seen.
- **Running at handoff:** `conwit3` (witness search, the 31 pairs `conwit2-2` did not finish, t < 50; results append
  to `div_conwit2.txt`): check `grep ^witness div_conwit2.txt`, verify, add to `div_gaps_hand.txt`, `divstatus.py`.
- **Next:** (1) `ordrun.py 120 8 div_ord1.txt` on all 33 (~350 order jobs); (2) `164/746` case c < b (Egyptian
  fraction 1/j + 1/j' = (24k-1)/(k(k+24)), depends on k mod 577); (3) homogeneous `530/781`, `530/782`, `531/782`:
  elliptic curves (no PARI here); (4) a `divattack.py` driver + one table per pair x method.
- **Speed ideas not done:** dedupe conic plans by canonical (Delta(t), K(t)) before solving (141-316 plans per pair,
  many equivalent); move square roots mod prime powers + CRT into `pellc` (one request per t); cache plan generation
  (sympy, ~12%) to disk; in `ordrun.py`, share work between orders of one pair (same eliminations).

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
positive integers exist? `div_status.txt` (`python3 divstatus.py`): **2,415 impossible, 18 solvable, 33 open**
(at midnight: 1,837 / 4 / 625; `51/781`, `51/769`, `166/404`, `530/815` (`hard530.py`, Vieta jumping) impossible and `51/983` solvable by hand, `div_gaps_hand.txt`,
not in Lean). All 12 witnesses re-checked with exact fractions. Every solution of a pair has three
numbers >= 601 (`bounded2.cpp`), so a pair is impossible when its four slots are proved.
- `lpdead.py`: a case is dead if multipliers of its equations and side conditions sum to <= -1 coefficientwise in the
  shifted variables (an LP proposes, exact rationals verify). This is what made the difference.
- `gaps2.py` = `gaps.py` + that test + sign splits on factors of weighted top forms. `gaps3.py` = `gaps2.py` + residue
  check, binary forms with no rational root, elimination between two equations linear in one variable, enumeration of a
  variable the LP bounds; `IMP=1` uses it for "no solution" of division-free sets.
- Controls every pass (`ctl/div601.txt`, `ctl/div1.txt`, 1,500 known-solvable pairs each): 0 false proofs.
- Runs: `divrun2.sh 10 20 6`, `divrun3.sh 10 120 7` (gaps2), `divrun3.sh 5 60 8` (gaps3; same file name, the script
  was regenerated to call gaps3). The old `divnight` run was stopped as obsolete.

**NEXT (division).** The 50 open, by shape (formulas cleared of denominators, each = 24):
- Both equations homogeneous of degree 2 (`530/781`, `530/782`, `531/782`): two quadrics in P^3 meet in a genus-1
  curve, so this is a rational point question on an elliptic curve. Rank 0 means a finite check; rank > 0 likely
  means a (huge) solution. Needs PARI/Sage (not installed).
- Formula 51, d = c(24a-b), other equation a conic (`51/*`, 5 left): eliminate d and a, get a quadratic in one
  variable. `51/781` and `51/769` fell to a Jacobi symbol obstruction modulo a modulus that depends on a variable
  (below), which no fixed-modulus residue check can see: a candidate move for `gaps3.py`. `51/983` is solvable, but
  its smallest witness found has d = 4,586,485,248 (Vieta jumping on the quadratic gives the family x = m, y = 24m,
  24 | m): searches bounded in size cannot settle such pairs, so look for families. Left: `744`, `811`, `901`, `999`,
  `1097` (discriminant a square for small values, but 24 | b+x fails): maybe families with large witnesses too.
- Denominator c-b (`164/*`, `165/*`, `167/*`): d = 24a(c-b) etc., cubic discriminants, again elliptic-looking.
- One or two slots left (`54/974`, `54/977`, `54/1049`, `182/1113`, `182/1115`, `164/784`, `164/1165`, `166/404`,
  `158/534`, `51/1053`, `183/1053`): probably the easiest; e.g. `166/404` slot d gives 23bc - 24b^2 = 24a, so b | 24a.
Then triples and exact sets.

**New tools (2026-12-24, day).** `survey48.py` (eliminations of the open pairs), `divsearch.py`/`divsearch2.py`
(S w + T = 0 with S linear in u: S | prem(T, S, u)(t), so a divisor search complete for each t; `166/404` had a
constant resultant: finite, `hard166.py`), `jactest.py` (Jacobi test on monomial resultants: no hit in original
variables; `769` needed x = 24a - b), `conics.py` (Hilbert symbols per t: these conics have rational points, the
obstructions are integral ones, cf. Bright-Loughran on Erdos-Straus), `pell.py` (exact integer points of conics:
LMM + units; recovers the `983` witness), `conwit.py` (for every pair and plan, also after p = (q+x)/k, fix t and take
the conic's integer points). Run: `run-exp conwit1 ... conwit.py 100 6 div_conwit1.txt` (t in [1,100), x in +-100):
check `grep ^witness div_conwit1.txt`, add witness lines to `div_gaps_hand.txt`, rerun `divstatus.py`.
Speed: the continued fractions are in C++ (`pellc.cpp`, GMP; build `g++ -O2 -o pellc pellc.cpp -lgmpxx -lgmp`),
requests batched, square roots mod m cached per prime power, Pell results memoised: 6.4x on `51/983` (90 s -> 14 s).
`conwit1` (slow version) was stopped after 6 pairs (`runs/div_conwit1_partial.txt`): witnesses for `49/999` and
`51/744`. **Running:** `run-exp conwit2 ... conwit.py 1 50 8 div_conwit2.txt` (run name `conwit2-2`) (first try at T=100 was OOM-killed by its cap: root cache; fixed) (all open pairs; extend later with
`conwit.py 100 300 ...`).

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
and **3537 of 3,871 division-free impossible sets**.
**After `leanfinal` (done, 3h32m): 3,847 of 3,871 division-free sets** (GenND 3,833 of 3,848, GenND2 re-export 114 of
114; 23 sets never exported, 1 fails); division slots unchanged (Gen 9,416/9,418, Gen2 160/170, Gen3 0/12: the four
pairs `5/718`, `5/720` (8 `Expected type must not contain free variables`) and `49/1020`, `49/1053` (heartbeats)). A pair also needs `bounded2` (two numbers <= 600), not in Lean.
**Ran:** `run-exp leanfinal ./leanfinal.sh` (rest of `GenND`, then re-export of failed or timed-out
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

## Lemma L: one argument for a whole class (`jactest2.py` finds plans, `lemmaL_check.py` re-derives them)

**Lemma L.** Let t >= 1 and n = A t^e - 1 with 24 | A, A > 0. Then (-1|n) = -1 and (p|n) = 1 for every prime p | 6t.
(n = -1 mod 8 gives (2|n) = 1; n = -1 mod 3, n = 3 mod 4 give (3|n) = -(n|3) = 1; for odd q | t, n = -1 mod q and
reciprocity give (q|n) = 1.) This is where 24 matters: every unit squared is 1 mod 24 (Carmichael lambda(24) = 2).

**Scheme.** E1 linear in v with a monomial coefficient; v eliminated: F = S w + T with S = s1(t) u + s0(t). As
w = -T/S > 0 and T has coefficients of one sign, sign(S) is forced; S | Res(t) = prem(T, S, u). If s1 = +-(A t^e - 1),
Res = K t^k and s0 = c t^j with K, c products of 2 and 3, then S = s0 (mod n) and gcd(S, n) = 1 give
sign(S) = (S|n) = (s0|n) = sign(c). So the pair is impossible whenever sign(S) != sign(c).
Proved this way (all positive integers, no slot conditions): `39/730`, `167/535`, `167/554`, `182/1113`, `183/530`
(and again `51/769`, `51/781`). Candidates needing x > 0 after a substitution, `183/747` (x = 24d - b) and `167/1003` (x = 24c - a), are dead ends:
positivity forces x < 0 there (b > 24d, resp. a > 24c).
Integrality (user's remark): formula 164, d/(c-b) + a = 24, forces d/(c-b) = 24 - a, so a <= 23 when c > b:
finite cases for `164/*`. `164/784` done this way (`hard164.py`: c > b impossible by sign, c < b bounded to m <= 654 and searched); `164/1165` the same way (`hard1165.py`, k <= 14,977); `164/746` next.
`45/730` (user's idea): c * (730) minus (45) eliminates b and d: a^2 - 24ac + c^2 + 24a = 0, Vieta jumping
(`hard45.py`). `elim2.py` looks for such two-variable equations in every open pair (Groebner, zero variables and
denominators excluded): only `45/730` has one.

## Pairs 51/781, 51/769, 51/983 by hand (`hard51_check.py` checks the algebra, the symbols on 599 values of y, and small cases)

Claim: (d/c + b)/a = 24 and a/d + c/b = 24 have no common solution in positive integers.
The first gives d = cx with x = 24a - b >= 1. Then the second is ab = cxy with y = 24b - c >= 1. Put a = (b+x)/24 and
c = 24b - y: b^2 + (x - 576xy)b + 24xy^2 = 0. So D = x(p^2 x - M) must be a square, with p = 576y - 1, M = 96y^2
(D > 0). Let g = gcd(x, p^2 x - M) = gcd(x, M). The two factors over g are coprime with square product, so
x = gu^2 and p^2 x - M = gv^2, hence g(p^2 u^2 - v^2) = M. Modulo p, 576y = 1, so M = 96/576^2 and
-3456 g v^2 = 1 (mod p), with 3456 = 6 * 24^2: -6g is a square modulo every prime factor of p, and the Jacobi symbol
(-6g | p) = 1. But p = -1 (mod 24) gives (-1|p) = -1, (2|p) = 1, (3|p) = -(p|3) = 1; and for an odd prime q | y,
p = -1 (mod q), so (q|p) = (-1|q)(-1)^((q-1)/2) = 1. As g | 96y^2, (g|p) = 1 and (-6g|p) = -1. Contradiction.

**51/769**, d/a - c/b = 24: with d = cx, a = (b+x)/24 it becomes cq = 24b(b+x), q = (24x-1)b - x > 0. Modulo q,
(24x-1)b = x, so (24x-1)^2 * 24b(b+x) = 576x^3 and q | 576x^3. Let n = 24x - 1 (coprime to 576x^3). Then
q = -x (mod n), so (q|n) = (-1|n)(x|n) = -(x|n), as n = 3 (mod 4). Every prime r | 576x^3 has (r|n) = 1 (r = 2, 3 as
above since n = -1 mod 24; odd r | x since n = -1 mod r). So (q|n) = 1 and (x|n) = 1: contradiction.

**51/983**, c/b - a/d = 24, is solvable: (a,b,c,d) = (331777, 7962624, 191103552, 4586485248); in general x = m,
y = c - 24b = 24m, b = 13824m^2, for 24 | m (from Vieta jumping: b b' = -24xy^2, the other root degenerate).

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
