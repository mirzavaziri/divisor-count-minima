import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import divisor_count_minima as d  # noqa: E402


def brute_sigma(m):
    best = None
    def rec(rem, maxf, cur):
        nonlocal best
        if rem == 1:
            if best is None or d.value(cur) < d.value(best):
                best = tuple(cur)
            return
        for f in range(min(rem, maxf), 1, -1):
            if rem % f == 0:
                rec(rem // f, f, cur + [f])
    rec(m, m, [])
    return best or ()


class DivisorCountMinima(unittest.TestCase):
    def test_known_values(self):
        for m, v in {1: 1, 2: 2, 4: 6, 8: 24, 12: 60, 16: 120, 60: 5040, 128: 83160, 180: 277200}.items():
            self.assertEqual(d.A(m), v, m)

    def test_branch_and_bound_against_all_signatures(self):
        for m in range(1, 1500):
            self.assertEqual(d.sigma(m), brute_sigma(m), m)

    def test_jump_points(self):
        self.assertEqual([m for m in range(2, 12001) if not d.induction_holds(m)], [10368, 11520])
        self.assertEqual(d.sigma(10368), (9, 4, 3, 3, 2, 2, 2, 2, 2))

    def test_irreducible(self):
        self.assertEqual([m for m in range(2, 6000) if d.irreducible(m)], [8, 72, 108, 162, 192, 243, 512, 1620, 5120])

    def test_factoring_and_bounds(self):
        self.assertEqual(d.ndiv(2 ** 32 + 1), 4)  # 641 * 6700417
        self.assertEqual(d.div_bounds(2 ** 60 - 1, d.pieces_2n(60, -1)), (d.ndiv(2 ** 60 - 1),) * 2)
        self.assertEqual(d.cyclo2(12), 13)

    def test_peaks(self):
        self.assertTrue(d.peak_status(d.A(12), 12))
        self.assertEqual([p for p in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31] if d.peak_status(2 ** (p - 1), p)], [3, 5, 7, 11, 17, 23])

    def test_twelve(self):
        self.assertEqual(d.sigma(2 ** 30 * 3 ** 4), (12, 6, 4, 4, 3, 3) + (2,) * 23)


if __name__ == '__main__':
    unittest.main()
