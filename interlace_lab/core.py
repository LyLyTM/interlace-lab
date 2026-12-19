"""Exact simulation of the Arratia-Bollobas-Sorkin interlace polynomial values.

Paper: Dongxu Li, Qi Yan, "A proof of the Arratia-Bollobas-Sorkin conjecture
on the interlace polynomial", arXiv:2612.28130 (submitted 17 Dec 2026).

For a simple graph G on n vertices with adjacency matrix A over GF(2),
q_G(1) counts the nonsingular principal submatrices of A (the empty matrix
counts as nonsingular), and p(G) = q_G(1) / 2^n.  The paper proves that the
values of p(G) above 1/3 are exactly (1 + 2^-r)/3 for odd r <= n, where
r = rank(I + A); equality in 2^r p(G) <= J_r (Jacobsthal) holds iff
deg q_G <= 2, and otherwise 2^r p(G) <= J_r - 1.  The proof averages over
even graphs H_y whose nonsingular diagonal completions N(H_y) are counted;
the cycle C_s uniquely maximises N(H) = J_s among even graphs of order s>=3,
and every extremal value is attained by a circle graph.

Everything here is exact integer arithmetic over GF(2) with bitmasks.
Graphs are adjacency-row bitmasks: rows[i] has bit j set iff i-j is an edge.
Only the Python standard library is used.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
import random


# ---------------------------------------------------------------- GF(2) --
def rank_gf2(rows):
    """Rank over GF(2) of a list of integer bitmask rows."""
    basis = {}
    r = 0
    for row in rows:
        x = row
        while x:
            b = x.bit_length() - 1
            if b in basis:
                x ^= basis[b]
            else:
                basis[b] = x
                r += 1
                break
    return r


def nullity_gf2(rows, ncols=None):
    if ncols is None:
        ncols = len(rows)
    return ncols - rank_gf2(rows)


def inverse_gf2(rows, n):
    """Inverse of a nonsingular n x n GF(2) matrix given as row bitmasks."""
    aug = [rows[i] | (1 << (n + i)) for i in range(n)]
    where = [-1] * n
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, n):
            if (aug[i] >> c) & 1:
                piv = i
                break
        if piv is None:
            raise ValueError("singular matrix")
        aug[r], aug[piv] = aug[piv], aug[r]
        where[c] = r
        for i in range(n):
            if i != r and ((aug[i] >> c) & 1):
                aug[i] ^= aug[r]
        r += 1
    inv = [0] * n
    for c in range(n):
        inv[c] = aug[where[c]] >> n
    return inv


def matvec_gf2(rows, v):
    out = 0
    for i, row in enumerate(rows):
        if bin(row & v).count("1") % 2:
            out |= 1 << i
    return out


# ---------------------------------------------------------------- graphs --
def graph_from_edges(n, edges):
    rows = [0] * n
    for i, j in edges:
        rows[i] |= 1 << j
        rows[j] |= 1 << i
    return rows


def edges_of(rows):
    n = len(rows)
    return [(i, j) for i in range(n) for j in range(i + 1, n)
            if (rows[i] >> j) & 1]


def degrees(rows):
    return [bin(r).count("1") for r in rows]


def is_even(rows):
    return all(d % 2 == 0 for d in degrees(rows))


def complement(rows):
    n = len(rows)
    full = (1 << n) - 1
    return [(full ^ rows[i]) & ~(1 << i) for i in range(n)]


def all_graphs(n):
    """Yield adjacency rows of every labelled simple graph on n vertices."""
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for em in range(1 << len(pairs)):
        yield graph_from_edges(
            n, [pairs[k] for k in range(len(pairs)) if (em >> k) & 1])


def random_graph(n, p, rng):
    return graph_from_edges(
        n, [(i, j) for i in range(n) for j in range(i + 1, n)
            if rng.random() < p])


# ------------------------------------------------------- named families --
def empty_graph(n):
    return [0] * n


def complete_graph(n):
    return graph_from_edges(n, combinations(range(n), 2))


def cycle_graph(n):
    if n < 3:
        raise ValueError("cycle needs n>=3")
    return graph_from_edges(n, [(i, (i + 1) % n) for i in range(n)])


def path_graph(n):
    return graph_from_edges(n, [(i, i + 1) for i in range(n - 1)])


def star_graph(n):
    return graph_from_edges(n, [(0, i) for i in range(1, n)])


def matching_graph(n):
    return graph_from_edges(n, [(i, i + 1) for i in range(0, n - 1, 2)])


def disjoint_cliques(sizes):
    rows = []
    base = 0
    n = sum(sizes)
    rows = [0] * n
    for s in sizes:
        for i in range(base, base + s):
            for j in range(base, base + s):
                if i != j:
                    rows[i] |= 1 << j
        base += s
    return rows


def petersen_graph():
    outer = [(i, (i + 1) % 5) for i in range(5)]
    inner = [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    spokes = [(i, 5 + i) for i in range(5)]
    return graph_from_edges(10, outer + inner + spokes)


def wheel_graph(n):
    """Cycle C_{n-1} plus a universal vertex (n>=4)."""
    rows = cycle_graph(n - 1) + [0]
    rows = [r | (1 << (n - 1)) for r in rows[:n - 1]]
    rows.append((1 << (n - 1)) - 1)
    return rows


def blow_up_clique(rows, vertex, copies):
    """Replace `vertex` by a clique of `copies` true twins (same closed nbhd).

    The paper (via ABS Proposition 38) notes p(G) is preserved.
    """
    n = len(rows)
    if copies < 1:
        raise ValueError("copies>=1")
    extra = copies - 1
    new_n = n + extra
    # map old index -> first new index; twins of `vertex` sit at the end
    pos = {}
    nxt = 0
    for i in range(n):
        if i == vertex:
            continue
        pos[i] = nxt
        nxt += 1
    twins = list(range(nxt, nxt + copies))
    out = [0] * new_n
    for i in range(n):
        if i == vertex:
            continue
        for j in range(n):
            if (rows[i] >> j) & 1:
                if j == vertex:
                    for t in twins:
                        out[pos[i]] |= 1 << t
                else:
                    out[pos[i]] |= 1 << pos[j]
    closed = [pos[j] for j in range(n)
              if j != vertex and ((rows[vertex] >> j) & 1)]
    for t in twins:
        for c in closed:
            out[t] |= 1 << c
        for u in twins:
            if u != t:
                out[t] |= 1 << u
    return out


def closed_neighborhoods(rows):
    n = len(rows)
    return [rows[i] | (1 << i) for i in range(n)]


def distinct_closed_neighborhoods(rows):
    return len(set(closed_neighborhoods(rows)))


# ------------------------------------------------- interlace polynomial --
def nullity_distribution(rows):
    """d[k] = #{S : nullity(A[S]) = k};  q_G(1+t) = sum_k d[k] t^k."""
    n = len(rows)
    d = Counter()
    for mask in range(1 << n):
        sub = [rows[i] & mask for i in range(n) if (mask >> i) & 1]
        d[bin(mask).count("1") - rank_gf2(sub)] += 1
    return dict(sorted(d.items()))


def q_at_1(rows):
    """Number of nonsingular principal submatrices (empty one included)."""
    n = len(rows)
    total = 0
    for mask in range(1 << n):
        if bin(mask).count("1") % 2 == 1:
            continue  # alternating matrix of odd order is singular
        sub = [rows[i] & mask for i in range(n) if (mask >> i) & 1]
        if rank_gf2(sub) == bin(mask).count("1"):
            total += 1
    return total


def p_value(rows):
    return Fraction(q_at_1(rows), 1 << len(rows))


def poly_coefficients(rows):
    """Coefficients a_j of q_G(x) = sum_j a_j x^j (a_0 = 0 for n>=1).

    From q_G(1+t) = sum_k d[k] t^k with t = x-1.
    """
    d = nullity_distribution(rows)
    deg = max(d) if d else 0
    a = [0] * (deg + 1)
    for k, dk in d.items():
        # dk * (x-1)^k
        for j in range(k + 1):
            from math import comb
            a[j] += dk * comb(k, j) * (-1) ** (k - j)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def degree_q(rows):
    return max(nullity_distribution(rows))


def rank_I_plus_A(rows):
    n = len(rows)
    return rank_gf2([rows[i] | (1 << i) for i in range(n)])


def jacobsthal(s):
    return (2 ** s - (-1) ** s) // 3


def extremal_values(n):
    """Predicted p values above 1/3: (1+2^-r)/3 for odd r<=n."""
    return [Fraction(1 + Fraction(1, 2 ** r), 3)
            for r in range(1, n + 1, 2)]


def c_k(k):
    return Fraction(1 + Fraction(1, 2 ** (2 * k - 1)), 3)


# ------------------------------------------- diagonal completions N(H) --
def completion_distribution(rows):
    """F_H(t) coefficients: f[k] = #{z : nullity(A(H)+Diag(z)) = k}."""
    n = len(rows)
    f = Counter()
    for z in range(1 << n):
        sub = [rows[i] | (((z >> i) & 1) << i) for i in range(n)]
        f[n - rank_gf2(sub)] += 1
    return dict(sorted(f.items()))


def n_completions(rows):
    return completion_distribution(rows).get(0, 0)


# ------------------------------------- averaging factorisation (Lemma 6) --
def factorisation(rows):
    """Find B (nonsingular principal submatrix of D=I+A, order r=rank D)
    and columns V with D = L^T B L, L = [I_r | V] after reordering.

    Returns (order, r, B, V_columns) where `order` lists the r chosen
    vertices first, then the rest; V_columns are r-bit masks.
    """
    n = len(rows)
    D = [rows[i] | (1 << i) for i in range(n)]
    r = rank_gf2(D)
    chosen = None
    for subset in combinations(range(n), r):
        sub = [sum(((D[i] >> j) & 1) << t for t, j in enumerate(subset))
               for i in subset]
        if rank_gf2(sub) == r:
            chosen = list(subset)
            B = sub
            break
    if chosen is None:
        raise AssertionError("no nonsingular principal submatrix of order r")
    rest = [i for i in range(n) if i not in chosen]
    order = chosen + rest
    Binv = inverse_gf2(B, r) if r else []
    V = []
    for j in rest:
        col = sum(((D[i] >> j) & 1) << t for t, i in enumerate(chosen))
        V.append(matvec_gf2(Binv, col) if r else 0)
    return order, r, B, V


def averaging_graphs(rows):
    """The even graphs H_y of Lemma 6, plus (r, V column types).

    M_y = B^{-1} + sum_j y_j v_j v_j^T; H_y has off-diagonal part of M_y.
    """
    order, r, B, V = factorisation(rows)
    Binv = inverse_gf2(B, r) if r else []
    graphs = []
    for y in range(1 << len(V)):
        M = list(Binv)
        for j, v in enumerate(V):
            if (y >> j) & 1:
                for i in range(r):
                    if (v >> i) & 1:
                        M[i] ^= v
        H = [M[i] & ~(1 << i) for i in range(r)]
        graphs.append(H)
    return graphs, r, V


def column_type(v, r):
    if v and (v & (v - 1)) == 0:
        return "unit"
    if v == (1 << r) - 1:
        return "all-ones"
    return "other"


# ------------------------------------------------------- circle graphs --
def interlace_graph_of_word(word):
    """Interlace graph of a double-occurrence word (each letter twice).

    Two letters are adjacent iff their occurrences alternate cyclically.
    Letters are relabelled 0..n-1 by first occurrence.
    """
    labels = []
    seen = {}
    for ch in word:
        if ch not in seen:
            seen[ch] = len(labels)
            labels.append(ch)
    n = len(labels)
    pos = [[] for _ in range(n)]
    for i, ch in enumerate(word):
        pos[seen[ch]].append(i)
    if any(len(p) != 2 for p in pos):
        raise ValueError("each letter must occur exactly twice")
    edges = []
    for a in range(n):
        for b in range(a + 1, n):
            (a1, a2), (b1, b2) = pos[a], pos[b]
            if (a1 < b1 < a2 < b2) or (b1 < a1 < b2 < a2):
                edges.append((a, b))
    return graph_from_edges(n, edges)


def circle_construction(r):
    """The paper's circle graph G_r for odd r>=3 attaining p = J_r/2^r.

    Word = (0,1,...,r-1) followed by (0,2,4,...,r-1,1,3,...,r-2).
    """
    if r < 3 or r % 2 == 0:
        raise ValueError("r odd >=3")
    m = (r - 1) // 2
    first = list(range(r))
    second = [0] + list(range(2, r, 2)) + list(range(1, r, 2))
    assert len(second) == r and m >= 1
    return interlace_graph_of_word(first + second)


def euler_circuit_count(word):
    """Count Euler circuits of the digraph read off a double-occurrence word.

    Arcs go from word[i] to word[i+1] (cyclically); every vertex has
    indegree=outdegree=2.  A pairing of incoming to outgoing arcs at each
    vertex (2 choices) either gives one circuit through all 2n arcs or
    several.  ABS Theorem 24: the count equals q_G(1) of the interlace
    graph.  Counts circuits up to cyclic rotation (pairings).
    """
    L = len(word)
    arcs = [(word[i], word[(i + 1) % L]) for i in range(L)]
    letters = sorted(set(word), key=lambda ch: word.index(ch))
    incoming = {v: [] for v in letters}
    outgoing = {v: [] for v in letters}
    for idx, (u, v) in enumerate(arcs):
        outgoing[u].append(idx)
        incoming[v].append(idx)
    if any(len(incoming[v]) != 2 or len(outgoing[v]) != 2 for v in letters):
        raise ValueError("need indegree=outdegree=2 everywhere")
    total = 0
    for choice in range(1 << len(letters)):
        nxt = {}
        for t, v in enumerate(letters):
            ins, outs = incoming[v], outgoing[v]
            if (choice >> t) & 1:
                nxt[ins[0]] = outs[1]
                nxt[ins[1]] = outs[0]
            else:
                nxt[ins[0]] = outs[0]
                nxt[ins[1]] = outs[1]
        # follow the circuit containing arc 0
        seen = 0
        cur = 0
        while True:
            seen += 1
            cur = nxt[cur]
            if cur == 0:
                break
        if seen == L:
            total += 1
    return total


# ------------------------------------------------------------ searching --
def hill_climb(n, rng, restarts=20, steps=400):
    """Greedy edge-flip hill climbing maximising q_G(1); returns (best_q, rows)."""
    best_q, best_rows = -1, None
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for _ in range(restarts):
        rows = random_graph(n, 0.5, rng)
        cur = q_at_1(rows)
        for _ in range(steps):
            improved = False
            order = pairs[:]
            rng.shuffle(order)
            for i, j in order:
                rows[i] ^= 1 << j
                rows[j] ^= 1 << i
                val = q_at_1(rows)
                if val > cur:
                    cur = val
                    improved = True
                else:
                    rows[i] ^= 1 << j
                    rows[j] ^= 1 << i
            if not improved:
                break
        if cur > best_q:
            best_q, best_rows = cur, [r for r in rows]
    return best_q, best_rows


def expected_q_random_graph(n):
    """Exact E[q_G(1)] over uniform labelled graphs.

    For |S|=2m, A[S] is a uniform alternating GF(2) matrix, nonsingular
    with probability prod_{i=1..m} (1 - 2^{-(2i-1)}).
    """
    from math import comb
    total = Fraction(0)
    for m in range(0, n // 2 + 1):
        prob = Fraction(1)
        for i in range(1, m + 1):
            prob *= 1 - Fraction(1, 2 ** (2 * i - 1))
        total += comb(n, 2 * m) * prob
    return total


def all_even_graphs(s):
    """Yield every labelled even graph on s vertices (2^((s-1)(s-2)/2) of them).

    Basis: fundamental cycles of the non-tree edges w.r.t. the star tree
    centred at 0; each even graph is a unique XOR of basis cycles.
    """
    if s == 1:
        yield [0]
        return
    basis = []
    for i in range(1, s):
        for j in range(i + 1, s):
            # triangle 0-i-j
            basis.append(graph_from_edges(s, [(0, i), (0, j), (i, j)]))
    for mask in range(1 << len(basis)):
        rows = [0] * s
        for k, b in enumerate(basis):
            if (mask >> k) & 1:
                for i in range(s):
                    rows[i] ^= b[i]
        yield rows
