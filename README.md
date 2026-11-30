# Consecutive k-full integers: verified searches for k = 3, 4, ..., 8

**Status: computational note. Not a proof. Not a claim of a record.**

## Question

`n` is **k-full** if `p^k | n` for every prime `p | n`. Erdos (1976) asked whether two
consecutive integers can both be 3-full; this is the weaker form of Erdos Problem #366
(<https://www.erdosproblems.com/366>), also discussed as problem B16 in Guy's *Unsolved
Problems in Number Theory*. The same question can be asked for k = 4, 5, ...

## Results

| k | bound | k-full numbers found | consecutive pairs | min gap |
|---|---|---:|---:|---:|
| 3 | `10^26` | 2,144,335,391 | **0** | 3 |
| 4 | `10^30` | 289,668,548 | **0** | 13 |
| 5 | `10^34` | 104,999,955 | **0** | 13 |
| 6 | `10^38` | 60,070,880 | **0** | 63 |
| 7 | `10^38` | 10,678,965 | **0** | 127 |
| 8 | `10^38` | 2,906,147 | **0** | 255 |

Counts of 3-full numbers:

| `N` | 3-full numbers `<= N` |
|---|---:|
| `10^6` | 307 |
| `10^9` | 3,721 |
| `10^12` | 41,136 |
| `10^15` | 434,572 |
| `10^18` | 4,480,253 |
| `10^19` | 9,718,457 |
| `10^22` | 98,566,055 |
| `10^24` | 460,160,083 |
| `10^26` | 2,144,335,391 |

### How fast do they grow: the constant, and a visible second-order term

The Dirichlet series of the 3-full indicator is

```
F(s) = prod_p (1 + p^(-3s)/(1 - p^(-s))) = zeta(3s) * G(s)
```

with `G` analytic at `s = 1/3`, so the standard Tauberian argument gives
`N_3(x) ~ c_3 x^(1/3)` with

```
c_3 = G(1/3) = prod_p (1 + 1/(p(1 - p^(-1/3)))) (1 - 1/p).
```

Evaluated over the primes below `10^8` and extrapolated in the tail (`log c(P)` behaves like
`-(k-1) P^(-1/(k-1)) / log P`): **`c_3 = 4.658616...`**. The same code run for `k = 2` gives
`2.1732381` against the exact `zeta(3/2)/zeta(3) = 2.1732543`, a relative error of `7e-6`, which
is the accuracy to trust here.

Dividing the counts by `x^(1/3)` shows the expected slow approach, and the deficit is not
noise - it has a clean shape:

| `x` | `N_3(x)` | `N_3(x)/x^(1/3)` | `(c_3 - ratio) * x^(1/12)` |
|---|---:|---:|---:|
| `10^12` | 41,136 | 4.1136 | 5.45 |
| `10^15` | 434,572 | 4.3457 | 5.56 |
| `10^18` | 4,480,253 | 4.4803 | 5.64 |
| `10^20` | 21,055,958 | 4.5364 | 5.67 |
| `10^22` | 98,566,055 | 4.5750 | 5.69 |
| `10^23` | 213,028,539 | 4.5896 | 5.70 |
| `10^24` | 460,160,083 | 4.6016 | 5.70 |
| `10^26` | 2,144,335,391 | 4.6198 | 5.69 |

The last column is constant to about 1%, over twelve orders of magnitude. That is the signature
of a second-order term `x^(1/4)`, i.e.

```
N_3(x) = 4.6586 x^(1/3) - 5.70 x^(1/4) + O(x^(1/5)?)
```

with the fit giving `c_3 = 4.6588` and coefficient `5.72` if only `10^24` and `10^26` are used -
consistent with the Euler product value. Relative error of the two-term model against the actual
counts: `7e-2` at `10^6`, `1.8e-3` at `10^15`, `1.2e-4` at `10^20`, `1.0e-5` at `10^26`.

Honest framing: `c_3` is computed (not guessed) and the method is calibrated on `k = 2` against
a known closed form; the `x^(1/4)` term is an empirical fit, not a theorem proved here. What the
data do show is that two terms already predict `N_3(10^26)` to five decimal places, and that
`4.6586 x^(1/3)` alone would overshoot by `0.8%` at `10^26`.

### The constants c_k, and a second-order term that can be checked exactly

Running the same Euler product for every `k` gives the constants below (`10^8` primes, tail
extrapolated). `k = 2` is a control: there the constant is known in closed form, and the computed
value misses it by `7e-6`.

| k | `c_k` | known closed form? |
|---|---:|---|
| 2 | 2.173238 | yes, `zeta(3/2)/zeta(3) = 2.1732543` |
| 3 | 4.658616 | no |
| 4 | 9.663873 | no |
| 5 | 19.419442 | no |
| 6 | 37.945571 | no |
| 7 | 72.369456 | no |
| 8 | 135.149791 | no |

(Accuracy degrades slowly with `k`, because the Euler-product tail behaves like
`p^(-1-1/(k-1))`; treat the last digits as indicative.)

Now the second-order term. For `k = 2` the whole Dirichlet series is a zeta ratio,
`F_2(s) = zeta(2s) zeta(3s) / zeta(6s)`, which has a second pole at `s = 1/3`. Standard Perron
then gives

```
N_2(x) = c_2 x^(1/2) + (zeta(2/3)/zeta(2)) x^(1/3) + ...
```

with `zeta(2/3)/zeta(2) = -1.4879507` (note `zeta(2/3) < 0`). So the deficit should satisfy
`(c_2 - N_2/x^(1/2)) * x^(1/6) -> 1.48795`. Measured from the counts:

| `x` | `(c_2 - N_2(x)/x^(1/2)) x^(1/6)` |
|---|---:|
| `10^12` | 1.4847 |
| `10^13` | 1.4852 |
| `10^14` | 1.4839 |
| `10^15` | 1.4826 |

Agreement is `0.3%`, with the residual drifting as the next term comes in. That is the
calibration: the procedure recovers a known coefficient to a few parts in a thousand.

For `k = 3` there is no such closed form, and one can check that no zeta ratio is available:
`F_3(2) = 1.0224866` while `zeta(4)zeta(6)/zeta(12) = 1.1008232`. So the coefficient has to be
measured, and the measurement is `5.70`:

| `x` | `(c_3 - N_3(x)/x^(1/3)) x^(1/12)` |
|---|---:|
| `10^12` | 5.45 |
| `10^15` | 5.56 |
| `10^18` | 5.64 |
| `10^20` | 5.67 |
| `10^22` | 5.70 |
| `10^23` | 5.70 |
| `10^24` | 5.70 |
| `10^26` | 5.69 |

So `N_3(x) = c_3 x^(1/3) - 5.70 x^(1/4) + ...`, and the `k = 2` calibration says the `5.70` is
good to about a percent, with the drift at small `x` being the next term.

Why `1/4`? Write `F(s) = zeta(3s) G(s)` with
`G(s) = prod_p (1 + p^(-3s)/(1-p^(-s)))(1 - p^(-3s))`. The product for `G` converges absolutely
only for `Re s > 1/4`, so pushing the Perron contour to that abscissa leaves an `x^(1/4)` term.
In general the exponent is `1/(k+1)`. For `k = 2` that same abscissa, `1/3`, happens to be occupied
by a genuine pole (of `zeta(3s)`, inside the zeta ratio), which is why its coefficient is exact. For
`k >= 3` there is no pole there, only the edge of convergence, so the coefficient is a
boundary-layer constant rather than a residue, and it is expected to drift logarithmically. That
is what the `k = 3` numbers do (5.45 `->` 5.70 `->` 5.69) instead of converging sharply.

For `k = 4` the same measurement does not settle: the effective exponent comes out near `1/20.8`
rather than `1/20`, and the implied coefficient slides from `15` to `16` across `10^24`-`10^30`.
More terms matter there, and the data are too short to separate them. Reported as unresolved.

## Small gaps

Every pair of 3-full numbers below `10^26` with gap at most 12:

| pair | gap |
|---|---:|
| 1, 8 | 7 |
| 8, 16 | 8 |
| 16, 27 | 11 |
| 27, 32 | 5 |
| 125, 128 | **3** |
| 2187, 2197 | 10 |

The minimum gap below `10^26` is **3**, attained only by `125 = 5^3` and `128 = 2^7`;
gaps 1 and 2 never occur. (`1` is 3-full vacuously, hence the pair `1, 8`.)

For k = 4 and k = 5 the minimum gap below the stated bounds is **13**, first attained by
`243 = 3^5` and `256 = 2^8`. For k = 6, 7, 8 the minimum gaps are 63, 127, 255, attained by
the pair `1, 2^k` (and, for k = 6, also by `64, 729`). For every k from 3 to 8 no two k-full
numbers below the listed bound are closer than that, so in particular no consecutive k-full
pair exists anywhere in the searched range.

Up to `10^19` the 3-full gaps have median about `3.99e11` and maximum `13,924,557,219,427`.

Below `10^26` the largest gap is `646,330,376,761,413,769`, between
`99,999,992,656,860,817,437,070,848` and `99,999,993,303,191,194,198,484,617`.
The mean gap near `x` is `3/c_3 * x^(2/3)` - about `0.644 * x^(2/3)`, so `1.39e17` at `10^26` -
and the record gap is `4.66` times that. The same ratio comes out at `10^24` (largest gap
`2.99999e16` against a mean of `6.44e15`: also `4.66`). So the gap distribution is self-similar,
scaling as `x^(2/3)`: nothing special happens near the record, only the first six gaps are
special, and they all sit below 2200.

## Method (complete, not heuristic)

For every `k >= 2`, a k-full `n` has a unique decomposition

```
n = A^k * R,   A = prod p^floor(e_p/k),   R = prod p^(e_p mod k)
```

so the exponents in `R` lie in `0..k-1` and every prime of `R` divides `A` (equivalently
`R | rad(A)^(k-1)`). Conversely every such `A^k * R` is k-full. Hence

```
{ n <= N : n k-full } = { A^k * R <= N : R | rad(A)^(k-1) }
```

is a duplicate-free, complete enumeration: loop over `A <= N^(1/k)` and, for each `A`, over
the `k^omega(A)` divisors of `rad(A)^(k-1)`.

## Correctness check

`check_enum.py` compares the enumeration against brute force (factor every integer below
`2 * 10^6`, check all exponents are at least k):

| k | brute force | enumeration | symmetric difference |
|---|---:|---:|---:|
| 3 | 395 | 395 | 0 |
| 4 | 147 | 147 | 0 |
| 5 | 77 | 77 | 0 |

The C enumeration (`kfull.c`) was checked against the Python numbers before being pushed
beyond them. Same bound, same count, same minimum gap every time:

| k | bound | Python count | C count | min gap |
|---|---|---:|---:|---:|
| 3 | `10^15` | 434,572 | 434,572 | 3 |
| 3 | `10^22` | 98,566,055 | 98,566,055 | 3 |
| 4 | `10^24` | 8,684,365 | 8,684,365 | 13 |
| 5 | `10^30` | 15,739,125 | 15,739,125 | 13 |

`kfull.c` stores values in `unsigned __int128`, so it reaches bounds where `2^64` is far too
small (`10^30`, `10^38`). It is a single file, no dependencies besides gcc:

```
gcc -O2 -o kfull.exe kfull.c
./kfull.exe 4 1000000000000000000000000000000    # k, then the bound as full digits
```

Timings on one core of a laptop: `k = 3` to `10^24` 137 s (peak RAM about 7.4 GB, sorting
4.6e8 values); `k = 4` to `10^30` 125 s (peak RAM about 4.6 GB, sorting 2.9e8 values); `k = 5` to `10^34` 29 s; `k = 6` to `10^38` 16 s; `k = 7` and `k = 8` a few
seconds. Memory is the binding constraint, not time: the whole sorted array has to fit. The
`10^38` runs stop there because `10^38` is already close to the `__int128` ceiling of about
`3.4 * 10^38`.

### Beyond RAM: external merge sort

`k = 3` to `10^26` means 2.14 billion values, 34 GB of 128-bit integers - too much for this
laptop's 16 GB. `kfull_ext.c` sorts in fixed-size runs (33.5M values, 512 MB), writes each run
to disk, then does one k-way merge with a binary heap, scanning gaps as the merged stream
passes. 64 runs, 34 GB written and read, 579 s end to end. The merge is exact: no sampling,
no Bloom filters, every value is compared to its true successor.

Cross-check at `10^22`: 98,566,055 values, exactly the count the independent Python
enumeration produced, with the same six small gaps.

## What this does *not* show

- It does not answer Erdos #366. It only rules out solutions below `10^26` for k = 3.
- Novelty is **not** established. OEIS A060355 records the *mixed* case (`n` 2-full, `n+1`
  3-full) up to `10^22`, with only `8/9` and `12167/12168` known. The published search bound
  for the purely 3-full case was not located by the author, so this note is not a claim of
  extending a record: it is a reproducible data point, now four orders of magnitude past
  `10^22`.
- The ABC conjecture implies only finitely many such pairs exist (remark by D. Turturean),
  so finding none is consistent with expectations.

## Reproduce

```
python3 cubefull_search.py 1e19     # k = 3, counts + pairs, < 2^64
python3 cubefull_gaps.py  1e19      # k = 3, gap statistics, < 2^64
python3 cubefull_1e22.py  1e22      # k = 3, full range
python3 cubefull_extra.py           # k = 3 to 1e22, k = 4 to 1e24, k = 5 to 1e30
python3 check_enum.py               # brute-force cross-check
gcc -O2 -o kfull.exe kfull.c && ./kfull.exe 6 100000000000000000000000000000000000000
gcc -O2 -o kfull_ext.exe kfull_ext.c && ./kfull_ext.exe 3 100000000000000000000000000 33554432
```

Pure Python 3, standard library only, single core.
`k = 3` to `10^22`: about 210 s, ~3.5 GB. `k = 4` to `10^24`: about 20 s.
`k = 5` to `10^30`: about 50 s.

## Citing

If you use this data, cite the note and, for the problem itself, the original Erdos sources
as listed on erdosproblems.com/366.

## Mixed case: 3-full `m` with 2-full `m + 1`

OEIS A060355 records the pairs `8/9` and `12167/12168` and states there are no others
below `10^22`. As an independent check running in the opposite direction, every 3-full
`m <= N` was enumerated and `m + 1` tested for 2-fullness by full factorization
(Miller-Rabin + Pollard rho):

| `N` | 3-full `m` tested | pairs found |
|---|---:|---|
| `10^15` | 434,572 | 8, 12167 |
| `10^17` | 2,062,437 | 8, 12167 |
| `10^18` | 4,480,253 | 8, 12167 |
| `10^19` | 9,718,457 | 8, 12167 |

No third pair appears below `10^17`. Both known pairs check out:

- `8 = 2^3` (3-full), `9 = 3^2` (2-full)
- `12167 = 23^3` (3-full), `12168 = 2^3 * 3^2 * 13^2` (2-full)

This is five orders of magnitude short of the recorded `10^22`. Extending it needs a
compiled factorizer: pure Python factorization of order `10^6` numbers near `10^19`
takes hours, and the machine used here has no C toolchain.

Reproduce with `python3 mixed_check.py 1e17` (about 250 s), or with the C version below.

### C implementation

`mixed_check.c` does the same enumeration with a Miller-Rabin + Pollard rho factorizer
over `unsigned __int128`, compiled with gcc 16.2.0 (MSYS2 UCRT64, installed on the D: drive).
It is roughly 15x faster than the Python version on this machine:

| bound | values checked | wall time | pairs |
|---|---:|---:|---|
| `10^18` | 4,480,253 | 275 s | 8, 12167 |
| `10^19` | 9,718,457 | 1029 s | 8, 12167 |

Build: `gcc -O2 -o mixed_check.exe mixed_check.c`, then `mixed_check.exe <N>`.
Above `1.8e19` the enumeration needs 128-bit values and this program does not cover it.

