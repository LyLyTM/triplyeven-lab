import itertools
import random
import unittest

from triplyeven.core import (
    add_ok,
    add_ok_independent,
    codewords,
    condition_failures,
    direct_sum,
    doubling,
    dual_basis,
    extensions_by_weight,
    extensions_census,
    greedy_dim,
    hamming84,
    hermitian_unital,
    is_triply_even_basis,
    max_dim_exact,
    puncture,
    rank,
    rm1,
    rm2_4,
    shorten,
    weight_enumerator,
    wt,
)


class TestBasisCriterion(unittest.TestCase):
    def test_criterion_matches_brute_force(self):
        rng = random.Random(42)
        for _ in range(300):
            n = rng.choice([8, 12, 16])
            basis = [rng.getrandbits(n) for _ in range(rng.randint(1, 5))]
            brute = all(wt(x) % 8 == 0 for x in codewords(basis))
            self.assertEqual(is_triply_even_basis(basis), brute)

    def test_pairwise_condition_is_not_enough(self):
        # Pairwise intersections divisible by 4, triple intersection odd:
        # the sum of all three has weight 4 mod 8.
        vs = [0x2957, 0x52D3, 0x3AE4]
        for a, b in itertools.combinations(vs, 2):
            self.assertEqual(wt(a & b) % 4, 0)
        self.assertEqual(wt(vs[0] & vs[1] & vs[2]) % 2, 1)
        self.assertFalse(is_triply_even_basis(vs))
        self.assertEqual(wt(vs[0] ^ vs[1] ^ vs[2]) % 8, 4)

    def test_generator_weights_are_not_enough(self):
        a = 0xFF
        b = 0x0FF0  # both weight 8, intersection weight 4 -> ok pair
        c = 0xF0F0  # intersection with a is 4, with b is 4, triple is 2
        self.assertTrue(is_triply_even_basis([a, b, c]))
        d = 0x3F03  # weight 8, but |a & d| = 2, not divisible by 4
        self.assertEqual(wt(d) % 8, 0)
        self.assertFalse(add_ok([a], d))


class TestConstructions(unittest.TestCase):
    def test_rm1_threshold(self):
        self.assertFalse(is_triply_even_basis(rm1(3)))  # weights 4 appear
        for m in (4, 5, 6):
            self.assertTrue(is_triply_even_basis(rm1(m)))

    def test_rm14_enumerator(self):
        self.assertEqual(weight_enumerator(rm1(4)), {0: 1, 8: 30, 16: 1})

    def test_rm15_enumerator(self):
        self.assertEqual(weight_enumerator(rm1(5)), {0: 1, 16: 62, 32: 1})

    def test_hamming84_doubly_even_self_dual(self):
        basis = hamming84()
        self.assertEqual(rank(basis), 4)
        self.assertTrue(all(wt(x) % 4 == 0 for x in codewords(basis)))
        self.assertEqual(
            set(codewords(basis)), set(codewords(dual_basis(basis, 8)))
        )
        self.assertFalse(is_triply_even_basis(basis))  # weight-4 words

    def test_doubling_hamming(self):
        d = doubling(hamming84(), 8)
        self.assertEqual(rank(d), 5)
        self.assertTrue(is_triply_even_basis(d))
        self.assertEqual(weight_enumerator(d), {0: 1, 8: 30, 16: 1})

    def test_doubling_needs_length_multiple_of_8(self):
        with self.assertRaises(ValueError):
            doubling(hamming84(), 12)

    def test_doubling_direct_sum_24_to_48(self):
        basis24 = direct_sum([(hamming84(), 8)] * 3)
        self.assertEqual(rank(basis24), 12)
        d = doubling(basis24, 24)
        self.assertEqual(rank(d), 13)
        self.assertTrue(is_triply_even_basis(d))

    def test_rm24_not_triply(self):
        self.assertFalse(is_triply_even_basis(rm2_4()))
        enum = weight_enumerator(rm2_4())
        self.assertIn(4, enum)


class TestMaximalityAndDimension(unittest.TestCase):
    def test_rm14_is_maximal(self):
        self.assertEqual(extensions_census(rm1(4), 16), [])

    def test_length8_maximal_dim1(self):
        self.assertEqual(extensions_census([0xFF], 8), [])
        best, _ = max_dim_exact(8)
        self.assertEqual(len(best), 1)

    def test_length12_max_dim2(self):
        best, _ = max_dim_exact(12)
        self.assertEqual(len(best), 2)
        self.assertTrue(is_triply_even_basis(best))

    def test_direct_sum_24_maximal(self):
        basis = direct_sum([(rm1(4), 16), ([0xFF], 8)])
        self.assertEqual(rank(basis), 6)
        self.assertTrue(is_triply_even_basis(basis))
        self.assertEqual(extensions_by_weight(basis, 24, (8, 16, 24)), [])

    def test_greedy_lower_bounds(self):
        self.assertGreaterEqual(len(greedy_dim(16, trials=10)), 5)
        # Greedy over weight-8 words only finds 5 at n=24; the direct
        # sum construction above gives 6, so greedy is not optimal here.
        self.assertGreaterEqual(len(greedy_dim(24, trials=10)), 5)


class TestShortenPuncture(unittest.TestCase):
    def test_puncture_rm14_breaks_triply(self):
        p = puncture(rm1(4), 0)
        self.assertEqual(weight_enumerator(p), {0: 1, 7: 15, 8: 15, 15: 1})

    def test_shorten_rm14_stays_triply(self):
        s = shorten(rm1(4), 0)
        self.assertEqual(rank(s), 4)
        self.assertEqual(weight_enumerator(s), {0: 1, 8: 15})
        self.assertTrue(is_triply_even_basis(s))


class TestHermitianUnital(unittest.TestCase):
    def test_q3_not_triply(self):
        points, blocks = hermitian_unital(3)
        self.assertEqual(len(points), 28)  # q^3+1
        self.assertTrue(all(wt(b) == 4 for b in blocks))  # q+1
        dual = dual_basis(blocks, len(points))
        self.assertEqual(len(dual), 7)  # q^2-q+1 still holds
        self.assertFalse(is_triply_even_basis(dual))

    def test_q5_not_triply(self):
        points, blocks = hermitian_unital(5)
        self.assertEqual(len(points), 126)
        dual = dual_basis(blocks, len(points))
        self.assertEqual(len(dual), 21)
        self.assertFalse(is_triply_even_basis(dual))

    def test_q7_triply_even(self):
        points, blocks = hermitian_unital(7)
        self.assertEqual(len(points), 344)
        self.assertEqual(len(blocks), 2107)
        self.assertTrue(all(wt(b) == 8 for b in blocks))
        dual = dual_basis(blocks, len(points))
        self.assertEqual(len(dual), 43)  # q^2-q+1
        self.assertEqual(condition_failures(dual), (0, 0, 0))
        # Random codewords, since 2^43 is too many to enumerate.
        rng = random.Random(1)
        for _ in range(2000):
            x = 0
            for b in dual:
                if rng.random() < 0.5:
                    x ^= b
            self.assertEqual(wt(x) % 8, 0)

    def test_q7_shortening(self):
        points, blocks = hermitian_unital(7)
        dual = dual_basis(blocks, len(points))
        short = shorten(dual, 0)
        self.assertEqual(rank(short), 42)  # q^2-q
        self.assertTrue(is_triply_even_basis(short))


if __name__ == "__main__":
    unittest.main()
