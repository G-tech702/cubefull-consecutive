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
| 3 | `10^27` | 4,626,664,451 | **0** | 3 |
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
| `10^25` | 993,533,517 |
| `10^26` | 2,144,335,391 |
| `10^27` | 4,626,664,451 |

### Growth: c_k, and the second-order terms in closed form

The 3-full Dirichlet series is `F_3(s) = prod_p (1 + p^(-3s)/(1-p^(-s)))`. There is an exact
identity behind everything below. With `y = p^(-s)`, multiplying by `(1-y)(1+y+...+y^(k-1))` gives
`(1 + y^k/(1-y)) = (1 + y^(k+1) + ... + y^(2k-1))/(1-y^k)`, so for every `k`

```
F_k(s) = zeta(ks) * prod_p (1 + p^(-(k+1)s) + ... + p^(-(2k-1)s)).
```

For `k = 2` this is the classical `zeta(2s) zeta(3s)/zeta(6s)`. The product converges absolutely
for `Re s > 1/(k+1)`, so after the pole at `s = 1/k` the next singularities are at
`s = 1/(k+1), 1/(k+2), ...`, and Perron gives

```
N_k(x) = c_k x^(1/k) + b_k x^(1/(k+1)) + d_k x^(1/(k+2)) + ...
```

with every coefficient an explicit Euler product. Factoring out `zeta((k+1)s)` as well and
evaluating what is left at `s = 1/(k+1)`:

```
b_k = zeta(k/(k+1)) * prod_p (1 + p^(-(k+1)s) + ... + p^(-(2k-1)s)) (1 - p^(-(k+1)s))
```

at `s = 1/(k+1)`. For `k = 2` this collapses to `zeta(2/3)/zeta(2)`, the exact value, which is the
check that the recipe is right.

| k | `c_k` | `b_k` |
|---|---:|---:|
| 2 | 2.173254313 | -1.487951 (exact) |
| 3 | 4.659266123 | -5.8726 |
| 4 | 9.669475484 | -16.981 |
| 5 | 19.445576084 | -42.740 |
| 6 | 38.034135048 | -98.998 |
| 7 | 72.616449928 | |
| 8 | 135.753422511 | |

The `c_k` are computed from the product over `p < 10^8` with the tail handled by the prime-zeta
function rather than a crude extrapolation; `k = 2` then reproduces `zeta(3/2)/zeta(3)` to nine
digits. **Correction:** the first version of this note quoted `c_3 = 4.658616` and inferred a
coefficient `5.70`. Both came from a bad tail extrapolation. The correct constant is
`c_3 = 4.6592661...`, and with it the naive two-term reading of the data is not flat at all:

| `x` | `N_3(x)` | `(c_3 - N_3/x^(1/3)) x^(1/12)` |
|---|---:|---:|
| `10^12` | 41,136 | 5.457 |
| `10^15` | 434,572 | 5.576 |
| `10^18` | 4,480,253 | 5.661 |
| `10^20` | 21,055,958 | 5.704 |
| `10^22` | 98,566,055 | 5.739 |
| `10^24` | 460,160,083 | 5.767 |
| `10^26` | 2,144,335,391 | 5.788 |
| `10^27` | 4,626,664,451 | 5.797 |

The rise from 5.46 to 5.80 is not noise: it is the `x^(1/5)` term still being felt. Fitting
`c_3 x^(1/3) + b x^(1/4) + d x^(1/5)` to `10^20..10^27` gives `b = 5.873`, `d = 1.681`, and the
same two values come out from any sub-range of the data (5.872-5.873, 1.679-1.681). The Euler
products above predict `b_3 = 5.8726` and `d_3 = 1.6824`. That is agreement to four digits between
a fit to integer counts and a closed-form product.

What that buys is a formula that can be checked where it was not fitted. With the analytic
coefficients,

```
N_3(x) = 4.6592661 x^(1/3) - 5.8726 x^(1/4) + 1.6824 x^(1/5)
```

predicts the count at `10^25` as 993,533,573; the run counted **993,533,517**, an error of 56
(`5.6e-8`). A second blind point, at the non-round bound `2 * 10^26`, predicts 2,702,977,132 against
a count of **2,702,977,115**: 17 off, `6.3e-9`. Across the whole range the same three terms are good
to `1.6e-4` at `10^12`, `3e-5` at `10^15`, and `2e-7` or better from `10^20` to `10^27`. The single
leading term `c_3 x^(1/3)` alone overshoots by `0.8%` at `10^26`; three terms are accurate to
`1e-8` at the far end.

The classical `k = 2` case plays the same game with a known answer: there the second coefficient is
`zeta(2/3)/zeta(2) = -1.4879507`, and the counts give 1.4847, 1.4852, 1.4839, 1.4826 at
`10^12..10^15` - right to 0.3%, with the residual drift being the next term.

For `k = 4` and `k = 5` the same prediction can be checked against counts that predate the formula.
Fitting `b` and `d` with `c_k` fixed gives `b = -16.96` at `k = 4` (predicted `-16.980`: 0.1%) and
`b = -42.4` at `k = 5` (predicted `-42.734`: 0.7%, on three decades and a correspondingly loose fit).
Three values of `k` agreeing to a fraction of a percent, plus the exact `k = 2` case, is the
evidence that the `x^(1/(k+1))` term is structural rather than a fitting artefact.

## Small gaps

Every pair of 3-full numbers below `10^27` with gap at most 12:

| pair | gap |
|---|---:|
| 1, 8 | 7 |
| 8, 16 | 8 |
| 16, 27 | 11 |
| 27, 32 | 5 |
| 125, 128 | **3** |
| 2187, 2197 | 10 |

The minimum gap below `10^27` is **3**, attained only by `125 = 5^3` and `128 = 2^7`;
gaps 1 and 2 never occur. (`1` is 3-full vacuously, hence the pair `1, 8`.)

For k = 4 and k = 5 the minimum gap below the stated bounds is **13**, first attained by
`243 = 3^5` and `256 = 2^8`. For k = 6, 7, 8 the minimum gaps are 63, 127, 255, attained by
the pair `1, 2^k` (and, for k = 6, also by `64, 729`). For every k from 3 to 8 no two k-full
numbers below the listed bound are closer than that, so in particular no consecutive k-full
pair exists anywhere in the searched range.

Up to `10^19` the 3-full gaps have median about `3.99e11` and maximum `13,924,557,219,427`.

Below `10^27` the largest gap is `2,999,993,730,000,327,601`, between
`999,999,685,000,033,074,998,842,375` and `999,999,688,000,032,447,998,875,136`.
The mean gap near `x` is `3/c_3 * x^(2/3)` - about `0.644 * x^(2/3)`, so `6.44e17` at `10^27` -
and the record gap is `4.66` times that. The same ratio came out at `10^26` (`6.46e17` against
`1.39e17`) and at `10^24` (`3.00e16` against `6.44e15`). So the gap distribution is self-similar,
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
no Bloom filters, every value is compared to its true successor. Pushing to `10^27` is 4.63
billion values, 138 runs, 69 GB on disk, 1224 s - the same code, just more disk.

Cross-check at `10^22`: 98,566,055 values, exactly the count the independent Python
enumeration produced, with the same six small gaps.

## What this does *not* show

- It does not answer Erdos #366. It only rules out solutions below `10^27` for k = 3.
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
python3 constants.py                # c_k and b_k for k = 2..8 (tail closed by prime zeta)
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

