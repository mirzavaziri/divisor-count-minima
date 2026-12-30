# The least number with m divisors

Archived version: [doi:10.5281/zenodo.25810683](https://doi.org/10.5281/zenodo.25810683).

Verification code for `A(m)`, the least positive integer with exactly `m` divisors (OEIS A005179), and for the
structure of its optimal exponent vectors.

A *signature* of `m` is a non-increasing list `F = (f_1, ..., f_s)` of integers `f_i >= 2` with product `m`; its value
is `N(F) = p_1^(f_1 - 1) ... p_s^(f_s - 1)`. Then `A(m)` is the least value, attained by a unique signature
`sigma(m)`, the *optimal vector* of `m`. The script finds `sigma(m)` by a branch and bound over signatures (in
logarithms, with exact integer comparison of near ties), so no table of `A(m)` is used. Divisor counts of large
neighbours `A(m) +- 1` are obtained by Pollard rho and Miller-Rabin; when a cofactor resists, rigorous lower and
upper bounds for the divisor count are used instead (after trial division up to `10^6`), and for `2^n +- 1` the
cyclotomic and Aurifeuillean factors are split off first.

## What the script checks

`divisor_count_minima.py` prints `PASS` or `FAIL` for each claim.

| claim | range (full run) |
|---|---|
| listed values of `A(m)`; brute force: `A(m)` is the first `n` with `d(n) = m` | `m <= 40` with `A(m) <= 10^6` |
| `A(2^k)` is the product of the first `k` Fermi-Dirac primes `q^(2^j)` (Ramanujan), and `d(A(2^k) +- 1) <= 2^(k-1)`, so `A(2^k)` is a peak of `d` | `2 <= k <= 18` |
| `d(A(m) +- 1) != m` | `3 <= m <= 300` |
| the primes `p <= 300` for which `A(p) = 2^(p-1)` is a peak (`d(n-1) < d(n) > d(n+1)`) are 3, 5, 7, 11, 17, 23, 47, 83, 107, 179, 263; each satisfies `2^(d(p-1)-2) < p`; apart from 3 and 17, `(p-1)/2` is prime | |
| every composite `m <= 300` has `A(m)` a peak; the coprime criterion `A(m) + 1 < H_r(m)` (`H_r(m)` the least number with at least `m` divisors and no prime factor among the `r` primes of `A(m)`) holds for exactly 139 of the 237 values | |
| for `m = 3^k` the coprime criterion holds for every `k <= 400` (certified by a knapsack bound on `d(n)`), and for `k = 600` the product of the `ceil(600 log2 3)` primes after `p_r` is smaller than `A(3^600)` | |
| multiplicative induction: `sigma(m)` arises from some `sigma(m/q)` by one move (insert `q`, or multiply one factor by `q`) for every `m` except the jump points 10368 and 11520 | `m <= 10^5` |
| the six listed jump points 10368, 11520, 138240, 9289728, 17694720, 46448640: their optimal vectors, and that no single move reaches them | |
| ordinary `m` satisfy `A(m) = A(m/q) p_Omega(m)^(q-1)`; square-free `m` are ordinary | `m <= 5000`, `m <= 20 000` |
| no `sigma(m/p)` is longer than `sigma(m)`; for odd `m` one move from `sigma(m/q)`, `q` the least prime factor, suffices; `sigma(3^120)` contains 27 | `m <= 10^5` |
| irreducible optimal vectors (not `sigma(a) (+) sigma(b)` for `ab = m`): a recount agrees with the listed 59 members, and every listed member above the recount bound is irreducible | recount `m <= 10^5`; members up to `10^7` |
| first factors of irreducible vectors are 4, 6, 8, 9, 10, 15; first appearance at lengths `pi(2^(c/l(c)))` = 2, 4, 4, 6, 11, 11; `sigma(2752512) = (8,7,4,3,2^12)`; the two families beyond `10^6` have length 11 | |
| birth of `r^e` in `sigma(r^k)` at length `pi(2^(r^(e-1)))`, irreducible | `(r, e)` = (2,2), (2,3), (2,4), (3,2), (5,2), (7,2) |
| `sigma(u r^L) = (r,...,r,u)` for `L < pi(2^r)` and `(ur, r, ..., r)` at `L = pi(2^r)`, irreducible | `u < r <= 7` |
| `sigma(11*2*3^8) = (11,6,3^7)`, `sigma(29*2*5^52) = (29,10,5^51)`, `sigma(29*3*5^52) = (29,15,5^51)` | |
| the factor 12: `sigma(2^30 3^4) = (12,6,4,4,3,3,2^23)`, `sigma(2^29 3^3 7) = (12,7,4,4,3,3,2^23)`; in the family `2^a * 3` it first leads at `a = 53`, length 46 | |

The quick run uses smaller ranges (`m <= 20 000` for the induction and the recount, primes up to 110, composite
`m <= 120`, `k <= 120`).

Not rerun here: the induction and the jump-point search up to `10^8` (here up to `10^5`, plus the six listed points
directly), the number of factors that change at each jump point, the completeness of the irreducible list between
`10^5` and `10^7` (only membership is checked), the share 90.6% of unions `sigma(a) (+) sigma(b) = sigma(ab)`, and
the search for the factor 12 over all numbers `2^a 3^b 5^c 7^d 11^e`.

## Running

```bash
python3 divisor_count_minima.py           # all checks, about 30 seconds (1 minute on a busy machine)
python3 divisor_count_minima.py --quick   # smaller ranges, about 5 seconds
python3 -m unittest discover -s tests     # unit tests
```

Python 3.8 or later, standard library only. The exit status is 0 exactly when every check passes. The output of a
full run is in `RESULTS.txt`.

## The game

The game at [leastdiv.arith.land](https://leastdiv.arith.land) builds its levels on these values: building
`A(m)` from a signature, the one-move levels from `sigma(m/q)` (including the jump points 10368 and 11520), and the
question on the prime peaks.

## License

MIT. See `LICENSE`.
