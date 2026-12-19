import random
import unittest
from collections import Counter
from fractions import Fraction

from interlace_lab.core import *


def is_cycle_rows(H):
    s = len(H)
    if s < 3 or any(d != 2 for d in degrees(H)):
        return False
    seen, stack = {0}, [0]
    while stack:
        u = stack.pop()
        for v in range(s):
            if (H[u] >> v) & 1 and v not in seen:
                seen.add(v)
                stack.append(v)
    return len(seen) == s


class TestBasics(unittest.TestCase):
    def test_empty_and_complete(self):
        for n in range(1, 9):
            self.assertEqual(q_at_1(empty_graph(n)), 1)
            self.assertEqual(q_at_1(complete_graph(n)), 2 ** (n - 1))
            self.assertEqual(p_value(complete_graph(n)), Fraction(1, 2))

    def test_known_polynomials(self):
        self.assertEqual(poly_coefficients(cycle_graph(5)), [0, 6, 5])
        self.assertEqual(poly_coefficients(wheel_graph(6)), [0, 12, 10])
        self.assertEqual(q_at_1(wheel_graph(6)), 22)
        self.assertEqual(distinct_closed_neighborhoods(wheel_graph(6)), 6)

    def test_path_fibonacci_star_linear(self):
        fib = [3, 5, 8, 13, 21, 34, 55, 89]
        for i, n in enumerate(range(3, 11)):
            self.assertEqual(q_at_1(path_graph(n)), fib[i])
            self.assertEqual(q_at_1(star_graph(n)), n)

    def test_poly_identities_random(self):
        rng = random.Random(5)
        for _ in range(60):
            n = rng.choice([4, 5, 6, 7])
            g = random_graph(n, 0.5, rng)
            a = poly_coefficients(g)
            self.assertEqual(a[0], 0)
            self.assertTrue(all(x >= 0 for x in a))
            self.assertEqual(sum(a), q_at_1(g))                    # q(1)
            self.assertEqual(sum(x * 2 ** j for j, x in enumerate(a)), 2 ** n)  # q(2)
            r = rank_I_plus_A(g)
            self.assertEqual(sum(x * (-1) ** j for j, x in enumerate(a)),
                             (-1) ** r * 2 ** (n - r))             # q(-1)

    def test_jacobsthal(self):
        self.assertEqual([jacobsthal(s) for s in range(8)],
                         [0, 1, 1, 3, 5, 11, 21, 43])


class TestSpectrumExhaustive(unittest.TestCase):
    def test_values_above_third_n_up_to_5(self):
        for n in range(1, 6):
            above = set()
            for g in all_graphs(n):
                qq = q_at_1(g)
                if 3 * qq > 2 ** n:
                    above.add(Fraction(qq, 2 ** n))
            self.assertEqual(above, set(extremal_values(n)), f"n={n}")

    def test_largest_below_third(self):
        for n in range(2, 6):
            best, chars = 0, set()
            for g in all_graphs(n):
                qq = q_at_1(g)
                if 3 * qq < 2 ** n:
                    if qq > best:
                        best, chars = qq, {(rank_I_plus_A(g), degree_q(g))}
                    elif qq == best:
                        chars.add((rank_I_plus_A(g), degree_q(g)))
            self.assertEqual(best, 2 ** n // 3)
            self.assertEqual(chars, {(2 * (n // 2), 2)})

    def test_theorem4_gap_and_equality(self):
        for n in range(1, 6):
            for g in all_graphs(n):
                r, deg = rank_I_plus_A(g), degree_q(g)
                scaled = Fraction(q_at_1(g), 2 ** (n - r))
                if deg <= 2:
                    self.assertEqual(scaled, jacobsthal(r))
                else:
                    self.assertLessEqual(scaled, jacobsthal(r) - 1)

    def test_p_above_third_iff(self):
        for g in all_graphs(5):
            above = 3 * q_at_1(g) > 32
            cond = degree_q(g) <= 2 and rank_I_plus_A(g) % 2 == 1
            self.assertEqual(above, cond)

    def test_stabilisation_threshold(self):
        # k largest distinct values are c_1..c_k iff n >= 2k-1 (n<=5 here)
        for n in range(1, 6):
            vals = sorted({Fraction(q_at_1(g), 2 ** n) for g in all_graphs(n)},
                          reverse=True)
            for k in range(1, 4):
                if n >= 2 * k - 1:
                    self.assertEqual(vals[:k], [c_k(i) for i in range(1, k + 1)])
                elif k <= len(vals):
                    self.assertNotEqual(vals[:k], [c_k(i) for i in range(1, k + 1)])


class TestEvenGraphs(unittest.TestCase):
    def test_cycle_uniquely_maximises(self):
        for s in range(3, 7):
            vals = Counter()
            for H in all_even_graphs(s):
                self.assertTrue(is_even(H))
                v = n_completions(H)
                self.assertEqual(v % 2, 1)          # N(H) always odd
                vals[v] += 1
            self.assertEqual(max(vals), jacobsthal(s))
            import math
            self.assertEqual(vals[jacobsthal(s)], math.factorial(s - 1) // 2)
            second = max(v for v in vals if v < jacobsthal(s))
            self.assertEqual(second, jacobsthal(s) - 2)

    def test_cycle_completion_distribution(self):
        for s in range(3, 11):
            self.assertEqual(
                completion_distribution(cycle_graph(s)),
                {0: jacobsthal(s), 1: 2 ** (s - 1), 2: jacobsthal(s - 1)})

    def test_evenness_is_needed(self):
        # star K1,3 is not even and beats J_4
        self.assertFalse(is_even(star_graph(4)))
        self.assertGreater(n_completions(star_graph(4)), jacobsthal(4))
        # path completions: N(P_s) = J_{s+1}
        for s in range(3, 8):
            self.assertEqual(n_completions(path_graph(s)), jacobsthal(s + 1))

    def test_n_odd_for_all_graphs_small(self):
        for g in all_graphs(5):
            self.assertEqual(n_completions(g) % 2, 1)


class TestAveraging(unittest.TestCase):
    def test_lemma6_identity(self):
        rng = random.Random(1)
        for n in range(1, 9):
            for _ in range(25):
                g = random_graph(n, 0.5, rng)
                Hs, r, V = averaging_graphs(g)
                self.assertTrue(all(is_even(H) for H in Hs))
                tot = Counter()
                for H in Hs:
                    for k, v in completion_distribution(H).items():
                        tot[k] += v
                self.assertEqual(dict(tot), nullity_distribution(g))
                avg = Fraction(sum(n_completions(H) for H in Hs), len(Hs))
                self.assertEqual(avg, Fraction(q_at_1(g), 2 ** (n - r)))

    def test_pairing_at_least_half_below(self):
        rng = random.Random(3)
        for _ in range(80):
            g = random_graph(9, 0.5, rng)
            Hs, r, V = averaging_graphs(g)
            below = sum(1 for H in Hs if n_completions(H) < jacobsthal(r))
            if below:
                self.assertGreaterEqual(2 * below, len(Hs))

    def test_proposition10_characterisation(self):
        rng = random.Random(11)
        for _ in range(200):
            n = rng.choice([5, 6, 7, 8])
            g = random_graph(n, rng.choice([0.3, 0.5, 0.8]), rng)
            order, r, B, V = factorisation(g)
            if r < 3:
                continue
            Binv = inverse_gf2(B, r)
            H0 = [Binv[i] & ~(1 << i) for i in range(r)]
            cond = is_cycle_rows(H0) and all(
                column_type(v, r) == "unit"
                or (r == 5 and column_type(v, r) == "all-ones") for v in V)
            equality = q_at_1(g) == jacobsthal(r) * 2 ** (n - r)
            self.assertEqual(cond, equality)

    def test_wheel_is_rank5_exception(self):
        g = wheel_graph(6)
        order, r, B, V = factorisation(g)
        self.assertEqual(r, 5)
        self.assertEqual([column_type(v, r) for v in V], ["all-ones"])


class TestConstructions(unittest.TestCase):
    def test_circle_construction_attains(self):
        for r in [3, 5, 7, 9, 11, 13]:
            g = circle_construction(r)
            self.assertEqual(q_at_1(g), jacobsthal(r))
            self.assertEqual(rank_I_plus_A(g), r)
            self.assertLessEqual(degree_q(g), 2)
            self.assertEqual(poly_coefficients(g),
                             [0, 2 * jacobsthal(r - 2), jacobsthal(r - 1)])

    def test_clique_blowup_preserves_p(self):
        g = circle_construction(7)
        for copies in [2, 3, 5]:
            h = blow_up_clique(g, 0, copies)
            self.assertEqual(p_value(h), p_value(g))
            self.assertEqual(len(h), 7 + copies - 1)

    def test_two_cliques_rank2(self):
        g = disjoint_cliques([3, 4])
        self.assertEqual(rank_I_plus_A(g), 2)
        self.assertEqual(p_value(g), Fraction(1, 4))  # 2^2 p = J_2 = 1

    def test_euler_circuits_equal_q(self):
        rng = random.Random(9)
        for _ in range(30):
            n = rng.choice([4, 5, 6])
            word = list(range(n)) * 2
            rng.shuffle(word)
            self.assertEqual(euler_circuit_count(word),
                             q_at_1(interlace_graph_of_word(word)))
        for r in [3, 5, 7, 9]:
            word = list(range(r)) + [0] + list(range(2, r, 2)) + list(range(1, r, 2))
            self.assertEqual(euler_circuit_count(word), jacobsthal(r))

    def test_expected_q_formula(self):
        for n in range(1, 7):
            total = sum(q_at_1(g) for g in all_graphs(n))
            count = 2 ** (n * (n - 1) // 2)
            self.assertEqual(Fraction(total, count), expected_q_random_graph(n))

    def test_hill_climb_lands_on_spectrum(self):
        rng = random.Random(7)
        bq, bg = hill_climb(8, rng, restarts=6, steps=60)
        self.assertIn(Fraction(bq, 256),
                      set(extremal_values(8)) | {Fraction(1, 2)})


if __name__ == "__main__":
    unittest.main()
