import itertools
import unittest
from collections import Counter

from pazlength.core import (
    census_pairs,
    census_pairs_f2,
    diag_matrix,
    generating_pairs_n2_formula,
    identity,
    length,
    mat_mul,
    matrix_unit,
    minpoly_degree,
    mul_f2,
    profile,
    profile_f2,
    rank,
    shift_matrix,
    to_tuple_f2,
    transpose,
    transpose_f2,
    word_count_bound,
)


class TestBasics(unittest.TestCase):
    def test_identity_and_mul(self):
        A = (1, 2, 3, 4)
        self.assertEqual(mat_mul(A, identity(2), 2, 5), A)
        self.assertEqual(mat_mul(identity(2), A, 2, 5), A)

    def test_f2_matches_generic(self):
        for A in range(512):
            for B in (0, 1, 73, 511):
                self.assertEqual(
                    to_tuple_f2(mul_f2(A, B, 3), 3),
                    mat_mul(to_tuple_f2(A, 3), to_tuple_f2(B, 3), 3, 2),
                )
                self.assertEqual(
                    profile_f2((A, B), 3),
                    profile((to_tuple_f2(A, 3), to_tuple_f2(B, 3)), 3, 2),
                )

    def test_single_generator_never_generates(self):
        # dim span{I, A, ...} = minpoly degree <= n < n^2 for n >= 2
        for n in (2, 3):
            for A in range(1 << (n * n)):
                dims, ell = profile_f2((A,), n)
                self.assertIsNone(ell)
                self.assertLessEqual(dims[-1], n)

    def test_minpoly_and_rank(self):
        self.assertEqual(minpoly_degree(shift_matrix(4), 4, 2), 4)
        self.assertEqual(minpoly_degree(identity(3), 3, 2), 1)
        self.assertEqual(rank(matrix_unit(0, 0, 3), 3, 2), 1)
        self.assertEqual(rank(shift_matrix(3), 3, 2), 3)


class TestCensusN2(unittest.TestCase):
    def test_census_f2_f3(self):
        for p, gen in ((2, 96), (3, 3888)):
            ells, profs = census_pairs(2, p)
            self.assertEqual(ells[2], gen)
            self.assertEqual(sum(ells.values()), p ** 8)
            # every generating pair has ell = 2 and profile (1, 3, 4)
            self.assertEqual(dict(profs), {(1, 3, 4): gen})

    def test_formula(self):
        for p, gen in ((2, 96), (3, 3888), (5, 300000), (7, 4840416)):
            self.assertEqual(generating_pairs_n2_formula(p), gen)


class TestCensusN3F2(unittest.TestCase):
    def test_census(self):
        ells, profs = census_pairs_f2(3)
        self.assertEqual(ells[3], 91392)
        self.assertEqual(ells[4], 37632)
        self.assertEqual(ells[None], 133120)
        self.assertEqual(
            dict(profs), {(1, 3, 7, 9): 91392, (1, 3, 6, 8, 9): 37632}
        )

    def test_ell3_requires_full_minpoly(self):
        deg = [minpoly_degree(to_tuple_f2(a, 3), 3, 2) for a in range(512)]
        rk = [rank(to_tuple_f2(a, 3), 3, 2) for a in range(512)]
        for A in range(512):
            for B in range(512):
                _, ell = profile_f2((A, B), 3)
                if ell == 3:
                    self.assertEqual((deg[A], deg[B]), (3, 3))
                    self.assertGreaterEqual(min(rk[A], rk[B]), 2)
                if ell is not None and min(deg[A], deg[B]) < 3:
                    self.assertEqual(ell, 4)


class TestFamilies(unittest.TestCase):
    def test_shift_plus_e11_extremal(self):
        # ell = 2n - 2, triangular increments 2,3,...,n,...,2,1
        for p in (2, 3, 5):
            for n in range(3, 9):
                dims, ell = profile(
                    (shift_matrix(n), matrix_unit(0, 0, n)), n, p
                )
                self.assertEqual(ell, 2 * n - 2)
                inc = [dims[i + 1] - dims[i] for i in range(len(dims) - 1)]
                self.assertEqual(
                    inc, list(range(2, n + 1)) + list(range(n - 1, 0, -1))
                )

    def test_diag_plus_shift_quadratic(self):
        # distinct diagonal entries, p > n: ell = n, dims 1 + k(k+1)
        for n, p in ((4, 5), (5, 7), (6, 7), (7, 11)):
            dims, ell = profile(
                (diag_matrix(list(range(n)), n, p), shift_matrix(n)), n, p
            )
            self.assertEqual(ell, n)
            for k in range(n):
                self.assertEqual(dims[k], 1 + k * (k + 1))

    def test_diag_shift_field_size_effect(self):
        # same integer pair, n = 5: ell 8 over F5 but 5 over F7
        S = (diag_matrix(list(range(5)), 5, 5), shift_matrix(5))
        self.assertEqual(length(S, 5, 5), 8)
        S7 = (diag_matrix(list(range(5)), 5, 7), shift_matrix(5))
        self.assertEqual(length(S7, 5, 7), 5)

    def test_field_dependence_example(self):
        A = (0, 0, 1, 1, 0, 0, 1, 1, 0)
        B = (0, 1, 1, 1, 0, 0, 0, 1, 0)
        self.assertEqual([length((A, B), 3, p) for p in (2, 3, 5)], [3, 4, 3])


class TestInvariance(unittest.TestCase):
    def test_affine_and_transpose_census_n3(self):
        ident = sum(1 << (i * 3 + i) for i in range(3))
        for A in range(512):
            for B in range(A, 512):
                _, ell = profile_f2((A, B), 3)
                # A -> A + I leaves every word space unchanged
                self.assertEqual(profile_f2((A ^ ident, B), 3)[1], ell)
                self.assertEqual(
                    profile_f2((transpose_f2(A, 3), transpose_f2(B, 3)), 3)[1],
                    ell,
                )

    def test_triples_n2(self):
        cnt = Counter()
        for S in itertools.product(range(16), repeat=3):
            cnt[profile_f2(S, 2)[1]] += 1
        self.assertEqual(cnt[1], 1344)
        self.assertEqual(cnt[2], 1344)
        self.assertEqual(cnt[None], 1408)

    def test_word_count_bound(self):
        self.assertEqual([word_count_bound(n) for n in (2, 3, 4, 5, 6, 8)],
                         [2, 3, 4, 4, 5, 6])

    def test_no_empty_product_ablation(self):
        # dropping the empty product can only keep or raise the length
        S = (shift_matrix(3), matrix_unit(0, 0, 3))
        self.assertEqual(profile(S, 3, 2)[1], 4)
        self.assertGreaterEqual(profile(S, 3, 2, empty=False)[1], 4)


if __name__ == "__main__":
    unittest.main()
