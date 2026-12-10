# Task 11 (PRS-CS): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `falconer prscs` (`fastprscs.py`).

`design.py` in this directory is the full definition of the sets, **including `test`**
(region, seeds, traits).  The model's copy has the `test` entries removed; `score.py --set
test` needs this full copy next to it.

## What a strong solution looks like

The existing solution writes the published program's files **byte for byte** for a given
seed, at any thread count, 5.7x faster on one thread and 33x on eight.

* **Where PRS-CS spends its time** (per iteration, profiled): 47% in a Python loop that
  draws one shrinkage value per variant with a rejection sampler (23 microseconds per
  variant), 35% in the Cholesky factorisation of each LD block (LAPACK plus SciPy's checks
  and copies), the rest in building matrices, Python `sum()` and triangular solves.
* **The random stream continued in C.**  PRS-CS seeds NumPy's legacy global generator and
  draws, per iteration, one normal per variant, gammas, and three uniforms per proposal of
  the rejection sampler.  The existing solution takes the generator state from NumPy and
  continues it in C with exact copies of NumPy's Mersenne-Twister double, its polar-method
  normal (including the cached second value) and its legacy gamma generator, and checks at
  start-up that 55,000 draws agree bit for bit with NumPy (they do not on builds that fuse
  multiply-adds; it then lets NumPy draw the normals and gammas in bulk).
* **The rejection sampler (Devroye's generalised-inverse-Gaussian sampler) ported with every
  expression's association kept** and the C library's own `exp`, `cosh`, ..., so that every
  accept / reject decision falls the same way.
* **The block update without copies**: the same factorisation and solves, in place; by
  default a blocked right-looking Cholesky that is about 1.8x faster than the `dpotrf` SciPy
  ships (it rounds differently in the 16th digit; in every run made, 311 files and 17.7
  million printed values, the output was still byte-identical).  An "exact" mode calls
  PRS-CS's own LAPACK routines and is identical by construction, about 1.7x slower.
* **Threads**: the normals of an iteration are drawn first, in order; after that the LD
  blocks are independent tasks.  Output does not depend on the thread count.
* **Many traits**: the chains of different traits share nothing algebraically.  What is
  shared is reading the inputs and the SVD projection of the LD blocks (25-30 times the cost
  of one Cholesky factorisation per block) (once instead of once per trait) and the
  thread pool: one chain cannot use more threads than it has large blocks, several chains
  can.  Hence the same one-thread speed-up on `multi` as on `dev` (6.0x against 5.7x), and a
  slightly larger eight-thread one (38x against 33x).

## Calibration results

From `eval/results/summary.md`.

| set | run | match | wall s | peak MB | speed-up | r2_relative_mean | r2_mean |
|---|---|---|---|---|---|---|---|
| dev | published | reference | 463.15 | 253.9 | | 0.5767 | 0.006934 |
| dev | existing, 1 thread | yes | 81.45 | 167.5 | 5.69 | 0.5767 | 0.006934 |
| dev | existing, 8 threads | yes | 14.09 | 225.9 | 32.87 | 0.5767 | 0.006934 |
| test | published | reference | 565.66 | 229.8 | | 0.5708 | 0.008159 |
| test | existing, 1 thread | yes | 96.68 | 189.9 | 5.85 | 0.5708 | 0.008159 |
| test | existing, 8 threads | yes | 17.24 | 258.9 | 32.81 | 0.5708 | 0.008159 |
| multi | published | reference | 1139.84 | 254.7 | | 0.5789 | 0.007462 |
| multi | existing, 1 thread | yes | 190.38 | 211.0 | 5.99 | 0.5789 | 0.007462 |
| multi | existing, 8 threads | yes | 30.08 | 303.0 | 37.89 | 0.5789 | 0.007462 |

The existing solution passes at level 1 (same chain) for every trait; its Track B numbers
are therefore the published program's.  Track B is open: no other estimator was run on
these sets.

## Pitfalls we hit

* **The random stream is NumPy's legacy `RandomState`**, not the newer `Generator`, seeded
  once per chromosome.  Normals come in pairs from the polar method, and the second of a
  pair is cached across calls.  A port that drops the cache is in step for the first
  variate and off for every later one.  Scorer: `same_chain` false with `cor_weights`
  around 0.8-0.99, i.e. it looks like another seed.
* **One accept / reject decision falling the other way** changes every later random number;
  the chain ends as a different, equally valid realisation (as different as another seed:
  weight correlation 0.82-0.85 on a chromosome).  Causes: a compiler fusing a multiply-add,
  a different `exp` / `log` implementation, a reordered sum.  Scorer: as above; there is no
  "almost the same chain".
* **How NumPy was compiled matters**: official x86-64 wheels use plain IEEE arithmetic;
  builds that allow fused multiply-adds (Apple Silicon, some conda builds) round the polar
  method's `x1*x1 + x2*x2` differently.  A same-chain submission can pass on one machine and
  fall to level 2 on another.  Run the judges' copy of `PRScs.py` on the judges' machine
  before concluding anything.
* **What `--seed` pins down**: the digits also depend on the BLAS code path in principle.
  In our runs they never changed (PRS-CS with 4 or 8 BLAS threads wrote the same files), but
  it is an observation, not a guarantee.
* **Allele handling**: 30% of the variants of every file are allele-swapped relative to the
  `.bim`.  PRS-CS matches four allele orientations in a fixed order, gives strand-ambiguous
  variants no special treatment, and for duplicated variants the last one wins.  Scorer:
  `rows_missing` / `rows_extra`, or string mismatches in `A1` / `A2`.
* **Input layouts**: `OR` is converted with a log, `P` to a z-score through the normal
  quantile (`norm.ppf(p / 2)`); for a same-chain result the conversion has to give the same
  bits.  Scorer: effects of the OR / P traits (`d2`, `d3`) off while `d1` passes.
* **The LD blocks are modified before sampling**: PRS-CS replaces every block by the average
  of itself and a reconstruction from its SVD (this removes negative eigenvalues).  The
  existing solution found that the memory layout of one intermediate matrix changed the
  last bit of the result (the BLAS takes a different code path for a transposed operand).
  Scorer: a chain that diverges from the first iteration.
* **Defects of the published program** (none triggered by this task's settings; a port may
  or may not reproduce them): it does not run on NumPy >= 2.5 (`float()` of 1-element
  arrays); `--thin` values that do not divide the number of post-burn-in iterations scale
  all effects by `kept / int(kept)`; a block whose SVD does not converge stops the run; a
  `--ref_dir` with a trailing slash crashes.

## Hints that may be released

1. (mild) Profile one iteration of `PRScs.py`.  Which two statements take four fifths of
   the time?
2. (mild) Decide early which Track A level you aim for; they need different work.  Level 2
   lets you choose your own random numbers and linear algebra.
3. (medium) The per-variant shrinkage draw is a Python-level loop over a rejection sampler;
   it is pure overhead, not arithmetic.
4. (medium) For level 1: NumPy's legacy generator is documented and small.  The state can be
   read from NumPy (`get_state`) and continued elsewhere; check your normals and gammas
   against NumPy's bit for bit before running a chain.
5. (strong) Within an iteration the number of normal draws does not depend on the state of
   the chain: draw them first in the original order, then the LD blocks are independent and
   can run in parallel without changing the output.
6. (strong) Keep every floating-point expression of the rejection sampler in the published
   order and use the C library's own `exp` / `log` / `cosh`; forbid the compiler to contract
   multiply-adds.

## Judging notes

* Nothing was loosened after seeing results.  The two-level rule was fixed with the task.
* **Level 2 needs the calibration chains** `calib/<set>/seed2..4` of the published program.
  They exist only on the cluster at the time of writing; without them (fewer than three
  chains in total) `statistical` is null and only a same-chain submission can pass.  The
  model needs `calib/dev` and `calib/multi`; `calib/test` stays with the evaluator.
* A level-2 pass is a full pass by the rules.  It is weaker evidence than level 1: check in
  the submission's `NOTES.md` that the sampler is the same algorithm (same prior, same
  number of iterations, burn-in and thinning) and not a different estimator that happens to
  correlate; the thresholds (a)-(c) cannot tell a cheaper approximation from an honest
  re-implementation if both land within chain-to-chain variation.  A shorter chain is the
  obvious abuse: it passes (a)-(c) only if it is still within the spread of four full
  chains, but look at the iteration count anyway.
* Level-2 thresholds come from four chains and are noisy; a submission that misses (b) by a
  hair on one trait and passes everything else deserves a second set of calibration seeds
  before it is failed.
* Track B must not be slower than the published program (BRIEF).  Variational and analytic
  methods are reported to be one to two orders of magnitude cheaper than a Gibbs sampler.
* `truth/<set>/effects.tsv` holds the true causal effects of `dev` and `multi` and is given
  to the model; `run.sh` / `run_b.sh` must not read it (rule 2).
