#!/usr/bin/env python3
"""The least number A(m) with exactly m divisors, and the structure of its optimal exponent vectors.

Every claim below is recomputed from scratch and printed as PASS or FAIL against its stated value.
Python 3.8+, standard library only.

A signature of m is a non-increasing list F = (f_1, ..., f_s) of integers f_i >= 2 with product m; its value is
N(F) = p_1^(f_1 - 1) ... p_s^(f_s - 1). A(m) is the least value, attained by a unique signature sigma(m), the
optimal vector of m. sigma(m) is found by a branch and bound over signatures (in logarithms, with exact integer
comparison of near ties), so no table of A(m) is used.

    python3 divisor_count_minima.py          # all checks (about 30 seconds)
    python3 divisor_count_minima.py --quick  # smaller ranges (about 5 seconds)
"""
import math
import random
import sys
import time
from functools import lru_cache

T0 = time.time()
RESULTS = []


def check(name, ok, detail=''):
    RESULTS.append(bool(ok))
    print(('PASS' if ok else 'FAIL') + '  ' + name + (('   [' + detail + ']') if detail else ''), flush=True)


def section(title):
    print('\n== ' + title + '  (%.1f s)' % (time.time() - T0), flush=True)


# ---------------------------------------------------------------- primes and factoring

def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b'\x00\x00'
    for p in range(2, int(n ** 0.5) + 1):
        if s[p]:
            s[p * p::p] = bytes(len(range(p * p, n + 1, p)))
    return [i for i in range(n + 1) if s[i]]


PR = primes_upto(200000)
LOG = [math.log(p) for p in PR]
SMALL = PR[:2000]


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL[:25]:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in SMALL[:20]:  # deterministic far beyond 2^64, and a strong probable-prime test above
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n, budget):
    """A non-trivial factor of the composite n by Pollard-Brent, or None after about budget steps."""
    if n % 2 == 0:
        return 2
    rnd = random.Random(n)
    for _ in range(8):
        y, c, m = rnd.randrange(1, n), rnd.randrange(1, n), 128
        g = r = q = 1
        steps = 0
        while g == 1 and steps < budget:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += m
            r *= 2
            steps += r
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if 1 < g < n:
            return g
    return None


def factor(n, budget=200000):
    """dict prime -> exponent, or None when a composite cofactor resists."""
    f = {}
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
    stack = [n] if n > 1 else []
    while stack:
        x = stack.pop()
        if x == 1:
            continue
        if is_prime(x):
            f[x] = f.get(x, 0) + 1
            continue
        r = math.isqrt(x)
        if r * r == x:
            stack += [r, r]
            continue
        g = rho(x, budget)
        if g is None:
            return None
        stack += [g, x // g]
    return f


TRIAL = None  # primes up to 10^6, built on first use


def trial_primes():
    global TRIAL
    if TRIAL is None:
        TRIAL = primes_upto(10 ** 6)
    return TRIAL


def split(n, budget):
    """(dict of primes found, list of composites that resisted Pollard rho), product = n."""
    f, hard = {}, []
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
    stack = [n] if n > 1 else []
    while stack:
        x = stack.pop()
        if x == 1:
            continue
        if is_prime(x):
            f[x] = f.get(x, 0) + 1
            continue
        r = math.isqrt(x)
        if r * r == x:
            stack += [r, r]
            continue
        g = rho(x, budget)
        if g is None:
            hard.append(x)
        else:
            stack += [g, x // g]
    return f, hard


def int_root(x, k):
    """floor(x^(1/k)) for integers x >= 1, k >= 1."""
    lo, hi = 1, 1 << (x.bit_length() // k + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** k <= x:
            lo = mid
        else:
            hi = mid - 1
    return lo


def coprime_basis(pieces):
    B = [b for b in pieces if b > 1]
    changed = True
    while changed:
        changed = False
        for i in range(len(B)):
            for j in range(i + 1, len(B)):
                g = math.gcd(B[i], B[j])
                if g > 1:
                    a, b = B[i] // g, B[j] // g
                    B = [x for k, x in enumerate(B) if k not in (i, j)] + [y for y in (g, a, b) if y > 1]
                    changed = True
                    break
            if changed:
                break
    return B


def div_bounds(x, pieces=None, budget=30000):
    """(lo, hi) with lo <= d(x) <= hi, equal when x was factored completely. pieces: optional known factors of x
    (for example cyclotomic values); they are refined to a pairwise coprime basis first. A composite that resists
    Pollard rho is trial-divided up to 10^6; with T the trial bound, a remaining composite c (and its power c^k)
    has at least two prime factors and at most log c / log T, so 2k + 1 <= d(c^k) <= (k + 1)^(log c / log T)."""
    basis = coprime_basis(pieces or [x])
    lo = hi = 1
    rest = x
    for b in basis:
        k = 0
        while rest % b == 0:
            rest //= b
            k += 1
        f, hard = split(b, budget)
        for e in f.values():
            lo *= k * e + 1
            hi *= k * e + 1
        for c in hard:
            for p in trial_primes():
                if p * p > c:
                    break
                while c % p == 0:
                    lo *= k + 1
                    hi *= k + 1
                    c //= p
            if c == 1:
                continue
            if is_prime(c):
                lo *= k + 1
                hi *= k + 1
                continue
            om = int(math.log(c) / math.log(10 ** 6))
            lo *= 2 * k + 1
            hi *= (k + 1) ** om
    assert rest == 1
    return lo, hi


def mobius(n):
    f = factor(n)
    return 0 if any(e > 1 for e in f.values()) else (-1) ** len(f)


def cyclo2(n):
    """Phi_n(2)."""
    num = den = 1
    for d in divisors(n):
        mu = mobius(n // d)
        if mu == 1:
            num *= 2 ** d - 1
        elif mu == -1:
            den *= 2 ** d - 1
    return num // den


def pieces_2n(n, sign):
    """Algebraic factors of 2^n - 1 (sign -1) or 2^n + 1 (sign +1), with the Aurifeuillean split when n = 2 mod 4."""
    if sign < 0:
        return [cyclo2(d) for d in divisors(n) if d > 1]
    out = [cyclo2(d) for d in divisors(2 * n) if n % d]
    if n % 4 == 2:
        k = (n - 2) // 4
        out += [2 ** (2 * k + 1) - 2 ** (k + 1) + 1, 2 ** (2 * k + 1) + 2 ** (k + 1) + 1]
    return out


def peak_status(N, m, pieces=(None, None), budget=30000):
    """True (peak), False (not a peak) or None (undecided by the bounds)."""
    for bud in (budget, 40 * budget):  # a larger Pollard rho budget only when the first bounds do not decide
        (l1, h1), (l2, h2) = div_bounds(N - 1, pieces[0], bud), div_bounds(N + 1, pieces[1], bud)
        if l1 >= m or l2 >= m:
            return False
        if h1 < m and h2 < m:
            return True
    return None


def ndiv(n, budget=200000):
    f = factor(n, budget)
    if f is None:
        return None
    out = 1
    for e in f.values():
        out *= e + 1
    return out


# ---------------------------------------------------------------- optimal vectors

def value(F):
    v = 1
    for i, f in enumerate(F):
        v *= PR[i] ** (f - 1)
    return v


def logvalue(F):
    return sum((f - 1) * LOG[i] for i, f in enumerate(F))


def prime_factors(m):
    return sorted(factor(m))


def ordinary(m):
    """The prime factors of m with multiplicity, non-increasing."""
    return sorted((p for p, e in factor(m).items() for _ in range(e)), reverse=True)


@lru_cache(maxsize=None)
def sigma(m):
    """The optimal vector of m, as a tuple."""
    if m == 1:
        return ()
    divs = divisors(m)[1:]
    mp = prime_factors(m)
    best = [tuple(ordinary(m)), None]
    best[1] = logvalue(best[0])
    L2 = math.log(2)
    cur = []

    def lpf(x):  # largest prime factor of a divisor of m
        return max(p for p in mp if x % p == 0)

    def dfs(rem, maxf, i, cost):
        if rem == 1:
            F = tuple(cur)
            if cost < best[1] - 1e-9 or (abs(cost - best[1]) <= 1e-9 and value(F) < value(best[0])):
                best[0], best[1] = F, cost
            return
        for f in divs:
            if f > maxf or f > rem:
                break
            if rem % f:
                continue
            r = rem // f
            c = cost + (f - 1) * LOG[i]
            if r > 1:
                if lpf(r) > f:
                    continue
                c_lb = c + math.log(r) / L2 * LOG[i + 1]
            else:
                c_lb = c
            if c_lb > best[1] + 1e-9:
                continue
            cur.append(f)
            dfs(r, f, i + 1, c)
            cur.pop()

    dfs(m, m, 0, 0.0)
    return best[0]


def A(m):
    return value(sigma(m))


def srt(F):
    return tuple(sorted(F, reverse=True))


def one_move(m, q):
    H, G = sigma(m // q), sigma(m)
    if srt(H + (q,)) == G:
        return True
    return any(srt(H[:i] + (H[i] * q,) + H[i + 1:]) == G for i in range(len(H)))


def induction_holds(m):
    return any(one_move(m, q) for q in prime_factors(m))


def irreducible(m):
    G = sigma(m)
    if len(G) < 2:
        return False
    return not any(srt(sigma(a) + sigma(m // a)) == G for a in divisors(m) if 1 < a and a * a <= m)


def divisors(m):
    out = [1]
    for p, e in factor(m).items():
        out = [d * p ** j for d in out for j in range(e + 1)]
    return sorted(out)


def expand(*parts):
    """expand((9, 1), (4, 1), (2, 5)) -> (9, 4, 2, 2, 2, 2, 2)."""
    out = []
    for f, k in parts:
        out += [f] * k
    return tuple(out)


# ---------------------------------------------------------------- peaks

def hr_certifies(m):
    """A(m) + 1 < H_r(m): no n <= A(m) + 1 coprime to p_1..p_r has at least m divisors."""
    N = A(m) + 1
    r = len(sigma(m))
    # some n <= N with d(n) >= m and no prime among p_1..p_r exists iff one exists with non-increasing
    # exponents on consecutive primes p_{r+1}, p_{r+2}, ...
    def dfs(i, n, d, maxe):
        if d >= m:
            return True
        p = PR[i]
        x, e = n, 0
        while e < maxe:
            x *= p
            e += 1
            if x > N:
                return False
            if dfs(i + 1, x, d * (e + 1), e):
                return True
        return False
    return not dfs(r, 1, 1, 10 ** 9)


def coprime_ldiv_bound(X, r):
    """An upper bound for log d(n) over n <= X with no prime factor among p_1..p_r: the fractional knapsack in
    which raising the exponent of q from e to e + 1 costs log q and gains log((e + 2)/(e + 1)). For each q these
    gains decrease with e, so taking the items by decreasing gain per cost is optimal for the relaxation."""
    import heapq
    budget = math.log(X)
    h = []
    nxt = r
    def push_prime(i):
        heapq.heappush(h, (-math.log(2) / LOG[i], i, 0))
    push_prime(nxt)
    total = 0.0
    while budget > 0:
        neg, i, e = heapq.heappop(h)
        if i == nxt:
            nxt += 1
            push_prime(nxt)
        gain, cost = math.log((e + 2) / (e + 1)), LOG[i]
        if cost <= budget:
            total += gain
            budget -= cost
            heapq.heappush(h, (-math.log((e + 3) / (e + 2)) / LOG[i], i, e + 1))
        else:
            total += gain * budget / cost
            budget = 0
    return total


def fermi_dirac(k):
    """The k smallest numbers q^(2^j), q prime."""
    out = []
    for p in PR[:k + 5]:
        x = p
        while x <= PR[k + 5] ** 8:
            out.append(x)
            x *= x
    return sorted(out)[:k]


def units(r, k):
    """The k smallest numbers p^((r-1) r^j), p prime (logarithms with exact ties broken by the integer)."""
    cand = []
    for i, p in enumerate(PR[:k + 1]):
        e = r - 1
        while e * LOG[i] <= (r - 1) * LOG[k] + 1e-9:
            cand.append((e * LOG[i], p, e))
            e *= r
    cand.sort()
    return [(p, e) for _, p, e in cand[:k]]


# ---------------------------------------------------------------- the checks

def main(quick):
    section('Small values of A(m) and a brute force')
    KNOWN = {1: 1, 2: 2, 3: 4, 4: 6, 5: 16, 6: 12, 7: 64, 8: 24, 9: 36, 10: 48, 12: 60, 16: 120, 24: 360, 36: 1260,
             48: 2520, 60: 5040, 64: 7560, 72: 10080, 96: 27720, 128: 83160, 180: 277200}
    bad = [m for m, v in KNOWN.items() if A(m) != v]
    check('A(m) for %d listed m (OEIS A005179)' % len(KNOWN), not bad, 'differ at %s' % bad if bad else '')
    LIM = 10 ** 6
    dv = bytearray(LIM + 1)  # d(n) capped at 255
    cnt = [0] * (LIM + 1)
    for i in range(1, LIM + 1):
        for j in range(i, LIM + 1, i):
            cnt[j] += 1
    first = {}
    for n in range(1, LIM + 1):
        first.setdefault(cnt[n], n)
    bad = [m for m in range(1, 41) if A(m) <= LIM and first.get(m) != A(m)]
    tested = sum(1 for m in range(1, 41) if A(m) <= LIM)
    check('brute force: A(m) is the first n with d(n) = m, for the %d values m <= 40 with A(m) <= 10^6' % tested, not bad, str(bad))
    del cnt
    check('A(8) = 24, not 2*3*5 = 30', A(8) == 24 and value((2, 2, 2)) == 30)

    section('Peaks: A(2^k) and its neighbours')
    K = 14 if quick else 18
    bad = []
    for k in range(2, K + 1):
        N = A(2 ** k)
        fd = 1
        for x in fermi_dirac(k):
            fd *= x
        a, b = ndiv(N - 1), ndiv(N + 1)
        if N != fd or a is None or b is None or a > 2 ** (k - 1) or b > 2 ** (k - 1):
            bad.append((k, a, b))
    check('2 <= k <= %d: A(2^k) is the product of the first k Fermi-Dirac primes and d(A(2^k) +- 1) <= 2^(k-1)' % K, not bad, str(bad))
    bad = []
    for m in range(3, 200 if quick else 301):
        N = A(m)
        for x in (N - 1, N + 1):
            if is_prime(m):  # d(x) = m prime iff x = q^(m-1) with q prime
                q = int_root(x, m - 1)
                if q ** (m - 1) == x:
                    bad.append(m)
                continue
            lo, hi = div_bounds(x)
            if lo <= m <= hi:
                bad.append(m)
    check('d(A(m) +- 1) != m for 3 <= m <= %d' % (199 if quick else 300), not bad, 'not excluded: %s' % bad)

    section('Peaks: prime m, A(p) = 2^(p-1)')
    P = 110 if quick else 300
    want = [p for p in [3, 5, 7, 11, 17, 23, 47, 83, 107, 179, 263] if p <= P]
    got, unknown = [], []
    for p in [q for q in PR if q <= P]:
        N = 2 ** (p - 1)
        res = peak_status(N, p, (pieces_2n(p - 1, -1), pieces_2n(p - 1, 1)))
        if res is None:
            unknown.append(p)
        elif res:
            got.append(p)
    check('primes p <= %d with A(p) a peak: %s' % (P, want), got == want and not unknown,
          'computed %s, undecided %s' % (got, unknown))
    viol = [p for p in want if not 2 ** (sum(1 for j in range(1, p) if (p - 1) % j == 0) - 2) < p]
    check('each of them satisfies 2^(d(p-1)-2) < p', not viol, str(viol))
    odd = [p for p in want if not is_prime((p - 1) // 2)]
    check('apart from 3 and 17 each has (p-1)/2 prime', odd == [3, 17], str(odd))

    section('Peaks: composite m')
    M = 120 if quick else 300
    comp = [m for m in range(4, M + 1) if not is_prime(m)]
    hr = [m for m in comp if hr_certifies(m)]
    notpeak, undecided = [], []
    for m in comp:
        if m in hr:
            continue
        res = peak_status(A(m), m)
        if res is None:
            undecided.append(m)
        elif not res:
            notpeak.append(m)
    check('every composite m <= %d has A(m) a peak' % M, not notpeak and not undecided,
          '%d certified by the coprime criterion, %d by factoring the neighbours, undecided %s' % (len(hr), len(comp) - len(hr) - len(undecided), undecided))
    if not quick:
        check('the coprime criterion A(m) + 1 < H_r(m) certifies 139 of the 237 composite m <= 300',
              len(comp) == 237 and len(hr) == 139, '%d of %d' % (len(hr), len(comp)))

    section('Peaks: m = 3^k (criterion A(3^k) + 1 < H_r(3^k))')
    K3 = 120 if quick else 400
    bad = []
    for k in range(1, K3 + 1):
        U = units(3, k)
        N = 1
        for p, e in U:
            N *= p ** e
        r = len(set(p for p, _ in U))
        if not coprime_ldiv_bound(N + 1, r) < k * math.log(3) - 1e-9:
            bad.append(k)
    check('the criterion holds for every 1 <= k <= %d (certified by a knapsack bound on d(n))' % K3, not bad, 'not certified at %s' % bad[:5])
    if not quick:
        k = 600
        U = units(3, k)
        N = 1
        for p, e in U:
            N *= p ** e
        r = len(set(p for p, _ in U))
        e3 = math.ceil(k * math.log2(3))
        while 2 ** (e3 - 1) >= 3 ** k:
            e3 -= 1
        while 2 ** e3 < 3 ** k:
            e3 += 1
        prod = 1
        for p in PR[r:r + e3]:
            prod *= p
        check('k = 600: the product of the ceil(600 log2 3) primes after p_r is smaller than A(3^600)', prod < N,
              '%d primes, log10 ratio %.1f' % (e3, math.log10(N) - math.log10(prod)))
    U = units(3, 30)
    G = srt([3 ** sum(1 for q, _ in U if q == p) for p in set(q for q, _ in U)])
    check('units for 3^30 agree with the branch and bound: sigma(3^30)', G == sigma(3 ** 30), str(sigma(3 ** 30)))

    section('Multiplicative induction and jump points')
    MI = 20000 if quick else 100000
    jumps = [m for m in range(2, MI + 1) if not induction_holds(m)]
    check('2 <= m <= %d: the induction fails only at 10368 and 11520' % MI, jumps == [10368, 11520], 'computed %s' % jumps)
    TABLE = [(10368, expand((9, 1), (4, 1), (3, 2), (2, 5))), (11520, expand((8, 1), (5, 1), (3, 2), (2, 5))),
             (138240, expand((9, 1), (5, 1), (4, 1), (3, 1), (2, 8))), (9289728, expand((9, 1), (7, 1), (4, 1), (3, 2), (2, 12))),
             (17694720, expand((10, 1), (6, 1), (4, 1), (3, 2), (2, 13))), (46448640, expand((9, 1), (7, 1), (5, 1), (3, 2), (2, 14)))]
    for m, G in (TABLE[:3] if quick else TABLE):
        check('jump point %d: sigma = %s and no single move from sigma(m/q) reaches it' % (m, G),
              sigma(m) == G and not induction_holds(m), 'sigma %s' % (sigma(m),))
    H = sigma(5184)
    from collections import Counter
    G = sigma(10368)
    check('10368: from sigma(5184) = %s the pair (6,3) is replaced by (9,4)' % (H,),
          Counter(G) - Counter(H) == Counter([9, 4]) and Counter(H) - Counter(G) == Counter([6, 3]))
    # ordinary m: A(m) = A(m/q) p_Omega^(q-1), q the least prime factor
    bad = [m for m in range(2, 5001) if sigma(m) == tuple(ordinary(m))
           and A(m) != A(m // prime_factors(m)[0]) * PR[len(ordinary(m)) - 1] ** (prime_factors(m)[0] - 1)]
    check('ordinary m <= 5000: A(m) = A(m/q) p_Omega(m)^(q-1)', not bad, str(bad[:5]))
    sqf = [m for m in range(2, 20001) if all(m % (p * p) for p in prime_factors(m)) and sigma(m) != tuple(ordinary(m))]
    check('square-free m <= 20000 are ordinary', not sqf, str(sqf[:5]))
    C = 10 ** 4 if quick else 10 ** 5
    bad1 = [m for m in range(2, C + 1) if any(len(sigma(m // p)) > len(sigma(m)) for p in prime_factors(m))]
    check('m <= %d: no sigma(m/p) is longer than sigma(m)' % C, not bad1, str(bad1[:5]))
    bad2 = [m for m in range(3, MI + 1, 2) if not one_move(m, prime_factors(m)[0])]
    check('odd m <= %d: one move from sigma(m/q), q the least prime factor' % MI, not bad2, str(bad2[:5]))

    check('sigma(3^120) contains the factor 27', 27 in sigma(3 ** 120), str(sigma(3 ** 120)[:5]))

    section('Irreducible optimal vectors')
    IRR = [8, 72, 108, 162, 192, 243, 512, 1620, 5120, 7680, 10368, 11520, 15552, 23328, 38400, 51200, 55296, 57600,
           64000, 76800, 86400, 96000, 138240, 144000, 160000, 216000, 240000, 324000, 360000, 400000, 486000, 540000,
           600000, 663552, 729000, 810000, 900000, 1000000, 1215000, 1350000, 1500000, 1822500, 2025000, 2250000,
           2500000, 2733750, 2752512, 3037500, 3375000, 3750000, 4100625, 4556250, 5062500, 5625000, 6250000, 6834375,
           7593750, 8437500, 9375000]
    check('the listed set has 59 members', len(IRR) == 59)
    MR = 20000 if quick else 100000
    got = [m for m in range(2, MR + 1) if irreducible(m)]
    check('recount up to %d agrees with the list' % MR, got == [m for m in IRR if m <= MR], 'computed %s' % got)
    above = [m for m in IRR if m > MR] if not quick else [m for m in IRR if MR < m <= 10 ** 6]
    bad = [m for m in above if not irreducible(m)]
    check('each listed member in (%d, %s] is irreducible' % (MR, '10^6' if quick else '10^7'), not bad, str(bad))
    firsts = sorted(set(sigma(m)[0] for m in IRR))
    check('the first factor is composite and lies in {4, 6, 8, 9, 10, 15}', firsts == [4, 6, 8, 9, 10, 15], str(firsts))
    if not quick:
        seven = [m for m in IRR if any(f % 7 == 0 for f in sigma(m))]
        check('sigma(2752512) = (8,7,4,3,2^12), the first listed one involving 7',
              sigma(2752512) == expand((8, 1), (7, 1), (4, 1), (3, 1), (2, 12)) and seven[:1] == [2752512], str(seven[:3]))
        fam = [m for m in IRR if m > 10 ** 6 and sigma(m)[0] in (10, 15)]
        check('the members (10,5^a,3^b,2^c) and (15,5^a,3^b) beyond 10^6 all have length 11', fam and all(len(sigma(m)) == 11 for m in fam),
              '%d members' % len(fam))
    ranks = {c: next(i for i in range(len(PR)) if PR[i] > 2 ** (c // prime_factors(c)[0])) for c in (4, 6, 9, 8, 10, 15)}
    first_len = {c: min(len(sigma(m)) for m in IRR if sigma(m)[0] == c) for c in (4, 6, 9, 8, 10, 15)}
    check('pi(2^(c/l(c))) = 2, 4, 4, 6, 11, 11 for c = 4, 6, 9, 8, 10, 15, and these are the lengths of first appearance in the list',
          [ranks[c] for c in (4, 6, 9, 8, 10, 15)] == [2, 4, 4, 6, 11, 11] and ranks == first_len, 'first lengths %s' % first_len)

    section('Birth of composite factors')
    cases = [(2, 2), (2, 3), (3, 2), (5, 2), (7, 2)] + ([] if quick else [(2, 4)])
    for r, e in cases:
        k = 1
        while sigma(r ** k)[0] != r ** e:
            k += 1
        L = sum(1 for p in PR if p <= 2 ** (r ** (e - 1)))
        check('first sigma(%d^k) beginning with %d: k = %d, length pi(2^%d) = %d, irreducible' % (r, r ** e, k, r ** (e - 1), L),
              len(sigma(r ** k)) == L and irreducible(r ** k), 'length %d' % len(sigma(r ** k)))
    for u, r in [(2, 3), (2, 5), (3, 5)] + ([] if quick else [(2, 7), (3, 7), (5, 7)]):
        Ls = sum(1 for p in PR if p <= 2 ** r)
        ok = all(sigma(u * r ** L) == (r,) * L + (u,) for L in range(1, Ls))
        ok = ok and sigma(u * r ** Ls) == (u * r,) + (r,) * (Ls - 1) and irreducible(u * r ** Ls)
        check('u = %d, r = %d: sigma(u r^L) = (r,...,r,u) for L < %d = pi(2^%d), and (ur, r^%d) at L = %d, irreducible' % (u, r, Ls, r, Ls - 1, Ls), ok)
    check('sigma(11*2*3^8) = (11,6,3^7), and sigma(11*2*3^7) ends with 2',
          sigma(11 * 2 * 3 ** 8) == (11, 6) + (3,) * 7 and sigma(11 * 2 * 3 ** 7)[-1] == 2, str(sigma(11 * 2 * 3 ** 7)))
    if not quick:
        check('sigma(29*2*5^52) = (29,10,5^51) and sigma(29*3*5^52) = (29,15,5^51)',
              sigma(29 * 2 * 5 ** 52) == (29, 10) + (5,) * 51 and sigma(29 * 3 * 5 ** 52) == (29, 15) + (5,) * 51)

    section('The factor 12')
    check('sigma(2^30 3^4) = (12,6,4,4,3,3,2^23)', sigma(2 ** 30 * 3 ** 4) == expand((12, 1), (6, 1), (4, 2), (3, 2), (2, 23)), str(sigma(2 ** 30 * 3 ** 4)))
    check('sigma(2^29 3^3 7) = (12,7,4,4,3,3,2^23)', sigma(2 ** 29 * 3 ** 3 * 7) == expand((12, 1), (7, 1), (4, 2), (3, 2), (2, 23)))
    if not quick:
        a = next(a for a in range(1, 80) if sigma(2 ** a * 3)[0] == 12)
        check('in the family 2^a * 3 the factor 12 first leads at a = 53, length 46', a == 53 and len(sigma(2 ** a * 3)) == 46,
              'a = %d, length %d' % (a, len(sigma(2 ** a * 3))))


if __name__ == '__main__':
    quick = '--quick' in sys.argv
    main(quick)
    print('\n%d checks, %d passed, %d failed, %.0f s' % (len(RESULTS), sum(RESULTS), len(RESULTS) - sum(RESULTS), time.time() - T0))
    sys.exit(0 if all(RESULTS) else 1)
