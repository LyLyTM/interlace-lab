"""15 exact tables for the Arratia-Bollobas-Sorkin interlace values.

Run:  PYTHONPATH=. python3 benchmarks/bench_interlace.py
"""
import math
import random
import statistics
import time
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


def main():
    t0 = time.time()

    # One exhaustive pass n<=6, reused by tables 1-4 and 15.
    spectrum = {}      # n -> Counter(q)
    joint = {}         # n -> {(r,deg): [count, maxq, minq]}
    deficit = {}       # n -> Counter((deg<=2, J_r - 2^r p))
    below = {}         # n -> (best q below 2^n/3, Counter((r,deg)))
    extremal_nbhd = {} # (n,q) -> Counter(distinct closed neighbourhoods)
    for n in range(1, 7):
        spectrum[n] = Counter()
        joint[n] = {}
        deficit[n] = Counter()
        best, chars = 0, Counter()
        for g in all_graphs(n):
            d = nullity_distribution(g)
            qq, deg, r = d[0], max(d), rank_I_plus_A(g)
            spectrum[n][qq] += 1
            cell = joint[n].setdefault((r, deg), [0, qq, qq])
            cell[0] += 1
            cell[1] = max(cell[1], qq)
            cell[2] = min(cell[2], qq)
            deficit[n][(deg <= 2, jacobsthal(r) - Fraction(qq, 2 ** (n - r)))] += 1
            if 3 * qq < 2 ** n:
                if qq > best:
                    best, chars = qq, Counter({(r, deg): 1})
                elif qq == best:
                    chars[(r, deg)] += 1
            if n in (5, 6) and qq == (11 if n == 5 else 22):
                extremal_nbhd.setdefault((n, qq), Counter())[
                    distinct_closed_neighborhoods(g)] += 1
        below[n] = (best, chars)

    print("== 1. Spectrum above 1/3, exhaustive labelled graphs n<=6 ==")
    for n in range(1, 7):
        above = {q: c for q, c in spectrum[n].items() if 3 * q > 2 ** n}
        pred = {(2 ** n + 2 ** (n - r)) // 3 for r in range(1, n + 1, 2)}
        total = sum(spectrum[n].values())
        print(f" n={n}: above={sorted(above.items())} predicted={sorted(pred)} "
              f"match={set(above) == pred} share={sum(above.values())}/{total} "
              f"={sum(above.values())/total:.4f} distinct q={len(spectrum[n])}")

    print("== 2. Largest value below 2^n/3 (Corollary 12) ==")
    for n in range(2, 7):
        best, chars = below[n]
        print(f" n={n}: best={best} floor(2^n/3)={2**n//3} "
              f"attained by (r,deg)={sorted(chars.items())} "
              f"gap above: next q={min(q for q in spectrum[n] if q > best)}")

    print("== 3. Joint (r=rank(I+A), deg q_G) at n=6: max scaled 2^r p vs J_r ==")
    for (r, deg) in sorted(joint[6]):
        cnt, mx, mn = joint[6][(r, deg)]
        print(f" r={r} deg={deg}: count={cnt} q in [{mn},{mx}] "
              f"max 2^r p={Fraction(mx, 2**(6-r))} J_r={jacobsthal(r)}")

    print("== 4. Deficit J_r - 2^r p at n=6 (Theorem 4 gap) ==")
    d2 = sorted((str(k[1]), v) for k, v in deficit[6].items() if k[0])
    d3 = sorted((k[1], v) for k, v in deficit[6].items() if not k[0])
    print(f" deg<=2 deficits: {d2}")
    print(f" deg>=3 deficits: min={d3[0][0]} count_at_min={d3[0][1]} "
          f"distribution={[(str(k), v) for k, v in d3]}")

    print("== 5. Even graphs: N(H) distribution, cycle uniquely maximal ==")
    for s in range(3, 8):
        vals = Counter(n_completions(H) for H in all_even_graphs(s))
        second = max(v for v in vals if v < jacobsthal(s))
        print(f" s={s}: #even={sum(vals.values())} J_s={jacobsthal(s)} "
              f"#max={vals[jacobsthal(s)]} (labelled cycles={(math.factorial(s-1)//2)}) "
              f"second={second} all odd={all(v % 2 for v in vals)} "
              f"mean N={sum(k*c for k, c in vals.items())/sum(vals.values()):.2f}")

    print("== 6. Cycle completion distribution F_Cs(t) = J_s + 2^(s-1) t + J_(s-1) t^2 ==")
    for s in range(3, 13):
        f = completion_distribution(cycle_graph(s))
        ok = f == {0: jacobsthal(s), 1: 2 ** (s - 1), 2: jacobsthal(s - 1)}
        print(f" s={s}: F={f} formula match={ok}")

    print("== 7. Circle-graph construction G_r and clique blow-ups ==")
    for r in [3, 5, 7, 9, 11, 13, 15, 17]:
        g = circle_construction(r)
        print(f" r={r}: q={q_at_1(g)} J_r={jacobsthal(r)} rank={rank_I_plus_A(g)} "
              f"deg={degree_q(g)} poly={poly_coefficients(g)}")
    g = circle_construction(7)
    for copies in [1, 2, 4, 8]:
        h = blow_up_clique(g, 0, copies)
        print(f" blow-up x{copies}: n={len(h)} q={q_at_1(h)} p={p_value(h)}")

    print("== 8. Rank-5 exception: distinct closed neighbourhoods of extremals ==")
    for (n, qq) in sorted(extremal_nbhd):
        print(f" n={n} q={qq}: {sorted(extremal_nbhd[(n, qq)].items())}")
    print(f" C5 poly={poly_coefficients(cycle_graph(5))} "
          f"wheel W6 poly={poly_coefficients(wheel_graph(6))} "
          f"distinct closed nbhds W6={distinct_closed_neighborhoods(wheel_graph(6))}")

    print("== 9. Averaging identity (Lemma 6) and pairing bound ==")
    rng = random.Random(3)
    fracs, checked = [], 0
    for _ in range(150):
        g = random_graph(9, 0.5, rng)
        Hs, r, V = averaging_graphs(g)
        tot = Counter()
        for H in Hs:
            for k, v in completion_distribution(H).items():
                tot[k] += v
        assert dict(tot) == nullity_distribution(g)
        checked += 1
        below_ct = sum(1 for H in Hs if n_completions(H) < jacobsthal(r))
        if below_ct:
            fracs.append(below_ct / len(Hs))
    print(f" identity verified on {checked} random n=9 graphs; "
          f"fraction of H_y below J_r: min={min(fracs):.3f} "
          f"mean={statistics.mean(fracs):.3f} (pairing bound: >=1/2 when any below)")

    print("== 10. Proposition 10 characterisation on random graphs ==")
    rng = random.Random(11)
    bad = eq = tot = 0
    for _ in range(400):
        n = rng.choice([5, 6, 7, 8, 9])
        g = random_graph(n, rng.choice([0.3, 0.5, 0.8]), rng)
        order, r, B, V = factorisation(g)
        if r < 3:
            continue
        tot += 1
        Binv = inverse_gf2(B, r)
        H0 = [Binv[i] & ~(1 << i) for i in range(r)]
        cond = is_cycle_rows(H0) and all(
            column_type(v, r) == "unit"
            or (r == 5 and column_type(v, r) == "all-ones") for v in V)
        equality = q_at_1(g) == jacobsthal(r) * 2 ** (n - r)
        eq += equality
        bad += cond != equality
    print(f" checked={tot} equality cases={eq} mismatches={bad}")

    print("== 11. Named families: q / rank(I+A) / deg ==")
    fams = [("empty", empty_graph), ("complete", complete_graph),
            ("cycle", cycle_graph), ("path", path_graph),
            ("star", star_graph), ("matching", matching_graph),
            ("wheel", wheel_graph)]
    for name, f in fams:
        lo = 4 if name == "wheel" else 3
        print(f" {name}: " + " ".join(
            f"n{n}:{q_at_1(f(n))}/{rank_I_plus_A(f(n))}/{degree_q(f(n))}"
            for n in range(lo, 13)))
    pg = petersen_graph()
    print(f" Petersen: q={q_at_1(pg)} p={float(p_value(pg)):.4f} "
          f"rank={rank_I_plus_A(pg)} deg={degree_q(pg)} poly={poly_coefficients(pg)}")

    print("== 12. Random graphs: mean p vs exact formula, share above 1/3 ==")
    rng = random.Random(42)
    for n in [6, 8, 10, 12, 16]:
        for p in [0.2, 0.5, 0.8]:
            trials = 300 if n <= 10 else 120
            vals = [q_at_1(random_graph(n, p, rng)) / 2 ** n
                    for _ in range(trials)]
            print(f" n={n} edge-p={p}: mean p(G)={statistics.mean(vals):.4f} "
                  f"max={max(vals):.4f} frac>1/3={sum(v > 1/3 for v in vals)/trials:.3f}")
    print(" exact E[p] uniform graphs: " + " ".join(
        f"n{n}:{float(expected_q_random_graph(n)/2**n):.4f}"
        for n in [6, 8, 10, 16, 30, 60, 200]))

    print("== 13. Hill climbing (edge flips) from random starts ==")
    for n in [7, 8, 9, 10, 11]:
        rng = random.Random(7)
        bq, bg = hill_climb(n, rng, restarts=8, steps=60)
        print(f" n={n}: best q={bq} p={Fraction(bq, 2**n)} "
              f"edges={len(edges_of(bg))} (global max q={2**(n-1)} at K_n)")

    print("== 14. Single edge-flip sensitivity of extremal graphs ==")
    for name, g in [("circle G9", circle_construction(9)),
                    ("K10", complete_graph(10)),
                    ("wheel W6", wheel_graph(6)),
                    ("two cliques 5+5", disjoint_cliques([5, 5]))]:
        n = len(g)
        drops = []
        for i in range(n):
            for j in range(i + 1, n):
                h = list(g)
                h[i] ^= 1 << j
                h[j] ^= 1 << i
                drops.append(q_at_1(h))
        print(f" {name}: n={n} q={q_at_1(g)} flip q min/med/max="
              f"{min(drops)}/{statistics.median(drops)}/{max(drops)} "
              f"flips keeping p>1/3: {sum(3*d > 2**n for d in drops)}/{len(drops)}")

    print("== 15. Euler circuits and stabilisation threshold n=2k-1 ==")
    for r in [3, 5, 7, 9, 11]:
        word = list(range(r)) + [0] + list(range(2, r, 2)) + list(range(1, r, 2))
        print(f" circulant word r={r}: Euler circuits={euler_circuit_count(word)} "
              f"J_r={jacobsthal(r)}")
    rng = random.Random(9)
    ok = 0
    for _ in range(60):
        n = rng.choice([5, 6, 7])
        word = list(range(n)) * 2
        rng.shuffle(word)
        ok += euler_circuit_count(word) == q_at_1(interlace_graph_of_word(word))
    print(f" random words: e(Gamma)=q_G(1) in {ok}/60 cases")
    for k in range(1, 5):
        row = []
        for n in range(1, 7):
            vals = sorted({Fraction(q, 2 ** n) for q in spectrum[n]}, reverse=True)
            row.append(f"n{n}:{'yes' if vals[:k] == [c_k(i) for i in range(1, k+1)] else 'no'}")
        print(f" k={k} top-k are c_1..c_k (threshold n>={2*k-1}): " + " ".join(row))

    print(f"\nTotal time: {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
