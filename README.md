# Consecutive 3-full integers: a verified search to 10^22

**Status: computational note. Not a proof. Not a claim of a record.**

## Question

A positive integer `n` is **3-full** (cube-full) if `p^3 | n` for every prime `p` dividing `n`.
Erdős (1976) asked whether any two *consecutive* integers can both be 3-full; this is the
weaker form of Erdős Problem #366 (<https://www.erdosproblems.com/366>), also discussed as
problem B16 in Guy's *Unsolved Problems in Number Theory*.

## Result

No two consecutive 3-full integers exist below `10^22`.
In fact no two 3-full integers below `10^22` differ by 1 or by 2: the smallest possible gap is 3.

| `N` | number of 3-full integers `<= N` |
|---|---:|
| `10^6` | 307 |
| `10^9` | 3,721 |
| `10^12` | 41,136 |
| `10^15` | 434,572 |
| `10^18` | 4,480,253 |
| `10^19` | 9,718,457 |
| `10^22` | 98,566,055 |

Gap statistics up to `10^19`:

- consecutive pairs (gap 1): **0**
- gaps `<= 6`: exactly two pairs
  - `27 = 3^3` and `32 = 2^5`, gap 5
  - `125 = 5^3` and `128 = 2^7`, gap 3
- minimum gap: **3**; maximum gap: `13,924,557,219,427`

## Method (complete, not heuristic)

Every 3-full `n` has a unique decomposition

```
n = A^3 * R,   A = prod p^floor(e_p/3),   R = prod p^(e_p mod 3)
```

so the exponents in `R` are 0, 1 or 2, and every prime of `R` divides `A`, i.e.
`R | rad(A)^2`. Conversely every `A^3 * R` with `R | rad(A)^2` is 3-full.
Therefore

```
{ n <= N : n is 3-full } = { A^3 * R <= N : R | rad(A)^2 }
```

is a duplicate-free, complete enumeration; it suffices to loop over `A <= N^(1/3)` and, for
each `A`, over the `3^omega(A)` divisors `R` of `rad(A)^2`.

## Correctness check

For `N = 2 * 10^5` the enumeration was compared against brute force (factor every integer,
check that all exponents are at least 3). The two sets agree; the only extra element on the
enumeration side is `n = 1`, which has no prime factors and is 3-full vacuously.

## What this does *not* show

- It does not answer Erdős #366. It only rules out solutions below `10^22`.
- Novelty is **not** established. OEIS A060355 records the *mixed* case (`n` 2-full, `n+1`
  3-full) up to `10^22`, with only `8/9` and `12167/12168` known. The published search bound
  for the purely 3-full case was not located by the author, so this note is not a claim of
  extending a record — it is a reproducible data point at the same order of magnitude.
- The ABC conjecture implies only finitely many such pairs exist (remark by D. Turturean),
  so finding none is consistent with expectations.

## Reproduce

```
python3 cubefull_search.py 1e19     # counts + consecutive pairs, < 2^64
python3 cubefull_gaps.py  1e19      # gap statistics, < 2^64
python3 cubefull_1e22.py  1e22      # full range, Python ints
```

Pure Python 3, standard library only, single core.
`10^19`: about 13 s, under 1 GB. `10^22`: about 173 s, ~3.5 GB (98.6M values sorted).

## Citing

If you use this data, cite the note and, for the problem itself, the original Erdős sources
as listed on erdosproblems.com/366.
