"""Exact laboratory for triply even binary linear codes.

A binary linear code is *triply even* when every codeword has Hamming
weight divisible by 8, and *maximal* when it is not properly contained
in any triply even code of the same length (definitions as in
Betsumiya--Kasai--Munemasa--Nogata, arXiv:2612.40547, abstract only).

Everything here is exact integer/bitmask arithmetic, standard library
only.  Codewords are Python ints; bit ``i`` is coordinate ``i``.

Basis criterion used throughout (standard, and brute-force checked in
the tests on small codes): a basis ``B`` spans a triply even code iff

* ``wt(b) == 0 (mod 8)``            for every ``b`` in ``B``,
* ``|supp(a) & supp(b)| == 0 (mod 4)`` for every pair ``a != b``,
* ``|supp(a) & supp(b) & supp(c)|`` is even for every triple.

Necessity is immediate from ``wt(a+b) = wt(a)+wt(b)-2|a&b|`` and the
analogous three-term identity; sufficiency follows by induction on the
number of summands.
"""

import itertools
import random


def wt(x):
    """Hamming weight of a bitmask."""
    return bin(x).count("1")


def rank(rows):
    """Rank over F2 of a list of bitmasks."""
    rows = list(rows)
    r = 0
    maxbit = max((row.bit_length() for row in rows), default=0)
    for col in range(maxbit):
        piv = next((i for i in range(r, len(rows)) if rows[i] >> col & 1), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i] >> col & 1:
                rows[i] ^= rows[r]
        r += 1
    return r


def add_ok(cur, v):
    """True iff ``v`` can be adjoined to triply even basis ``cur``.

    Checks the three basis conditions for ``v`` against ``cur``; does
    not check linear independence (see :func:`add_ok_independent`).
    """
    if wt(v) % 8:
        return False
    for a in cur:
        if wt(a & v) % 4:
            return False
    for a, b in itertools.combinations(cur, 2):
        if wt(a & b & v) % 2:
            return False
    return True


def add_ok_independent(cur, v):
    """Like :func:`add_ok`, plus ``v`` outside the span of ``cur``."""
    return add_ok(cur, v) and rank(cur + [v]) == len(cur) + 1


def condition_failures(basis):
    """Count basis-condition failures: (bad weights, bad pairs, bad triples)."""
    bad_w = sum(1 for b in basis if wt(b) % 8)
    bad_p = sum(1 for a, b in itertools.combinations(basis, 2) if wt(a & b) % 4)
    bad_t = sum(
        1 for a, b, c in itertools.combinations(basis, 3) if wt(a & b & c) % 2
    )
    return bad_w, bad_p, bad_t


def is_triply_even_basis(basis):
    return condition_failures(basis) == (0, 0, 0)


def codewords(basis):
    """All codewords spanned by ``basis`` (only for small dimension)."""
    out = [0]
    for b in basis:
        out += [x ^ b for x in out]
    return out


def weight_enumerator(basis):
    """Dict weight -> count over all codewords (small dimension only)."""
    enum = {}
    for x in codewords(basis):
        enum[wt(x)] = enum.get(wt(x), 0) + 1
    return dict(sorted(enum.items()))


def rref(rows, n):
    """Reduced row echelon form over F2; returns (rows, pivot columns)."""
    rows = list(rows)
    pivots = []
    r = 0
    for col in range(n):
        piv = next((i for i in range(r, len(rows)) if rows[i] >> col & 1), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i] >> col & 1:
                rows[i] ^= rows[r]
        pivots.append(col)
        r += 1
        if r == len(rows):
            break
    return rows[:r], pivots


def dual_basis(rows, n):
    """Basis of the orthogonal complement of span(rows) in F2^n."""
    rr, pivots = rref(rows, n)
    pivot_set = set(pivots)
    basis = []
    for f in range(n):
        if f in pivot_set:
            continue
        v = 1 << f
        for row, pc in zip(rr, pivots):
            if row >> f & 1:
                v |= 1 << pc
        basis.append(v)
    return basis


def puncture(basis, coord):
    """Delete coordinate ``coord`` from every basis vector."""
    out = []
    for v in basis:
        lo = v & ((1 << coord) - 1)
        hi = v >> (coord + 1)
        out.append(lo | (hi << coord))
    return out


def shorten(basis, coord):
    """Shorten at ``coord``: subcode vanishing there, then puncture.

    Returns a basis of the shortened code (length drops by one).
    """
    rows = [v for v in basis if not (v >> coord & 1)]
    ones = [v for v in basis if v >> coord & 1]
    if ones:
        rows += [v ^ ones[0] for v in ones[1:]]
    return puncture(rows, coord)


# ---------------------------------------------------------------- codes


def rm1(m):
    """First-order Reed--Muller RM(1, m): affine linear functions on F2^m."""
    basis = [
        sum(((p >> j) & 1) << p for p in range(1 << m)) for j in range(m)
    ]
    basis.append((1 << (1 << m)) - 1)
    return basis


def rm2_4():
    """RM(2, 4): monomials of degree <= 2 on F2^4, a [16, 11] code.

    Not triply even (it has weight-4 words); used as a doubly even
    input only after passing to its even-weight subcode checks in the
    benchmarks.  Kept for ablation.
    """
    basis = []
    for j in range(4):
        basis.append(sum(((p >> j) & 1) << p for p in range(16)))
    for a, b in itertools.combinations(range(4), 2):
        basis.append(
            sum((((p >> a) & 1) & ((p >> b) & 1)) << p for p in range(16))
        )
    basis.append((1 << 16) - 1)
    return basis


def hamming84():
    """Extended Hamming [8, 4] basis (doubly even, self-dual)."""
    return [0b11111111, 0b11110000, 0b11001100, 0b10101010]


def doubling(basis, n):
    """Doubling of a doubly even code of length ``n`` (``n % 8 == 0``).

    Maps ``c -> (c, c)`` and adjoins ``(1...1, 0...0)``.  If the input
    is doubly even then ``wt(c, c) = 2 wt(c)`` is divisible by 8, the
    adjoined word has weight ``n``, pairwise intersections are
    ``2|a&b|`` resp. ``wt(a)``, and triple intersections are even, so
    the output is triply even of length ``2n`` and dimension ``k+1``.
    This is the elementary shadow of the (generalized) doubling the
    abstract mentions; the paper's exact construction is not in the
    abstract, so no equivalence is claimed.
    """
    if n % 8:
        raise ValueError("doubling here needs n divisible by 8")
    return [c | (c << n) for c in basis] + [(1 << n) - 1]


def direct_sum(blocks):
    """Direct sum of codes given as (basis, length) pairs."""
    out = []
    offset = 0
    for basis, n in blocks:
        out += [b << offset for b in basis]
        offset += n
    return out


# ------------------------------------------------------- Hermitian unital


def _gf_psq(p):
    """GF(p^2) as pairs (a, b) = a + b*t with t^2 = d, d a non-residue."""
    squares = {x * x % p for x in range(p)}
    d = next(x for x in range(2, p) if x not in squares)

    def mul(x, y):
        a, b = x
        c, e = y
        return ((a * c + b * e * d) % p, (a * e + b * c) % p)

    def add(x, y):
        return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)

    def pw(x, k):
        r = (1, 0)
        for _ in range(k):
            r = mul(r, x)
        return r

    def inv(x):
        nrm = (x[0] * x[0] - d * x[1] * x[1]) % p
        ni = pow(nrm, -1, p)
        return (x[0] * ni % p, (-x[1] * ni) % p)

    return mul, add, pw, inv


def hermitian_unital(p):
    """Hermitian unital of order ``p`` (``p`` prime), from scratch.

    Points are the isotropic points of ``x^(p+1)+y^(p+1)+z^(p+1)=0``
    in PG(2, p^2); blocks are the secant lines, each meeting the curve
    in ``p+1`` points.  Returns ``(points, blocks)`` with blocks as
    bitmasks over the point list.  This is the classical construction
    named in the abstract; the lab does not read the paper's proof.
    """
    mul, add, pw, inv = _gf_psq(p)
    elems = [(a, b) for a in range(p) for b in range(p)]
    zero = (0, 0)

    def normalize(triple):
        for c in triple:
            if c != zero:
                ci = inv(c)
                return tuple(mul(v, ci) for v in triple)
        raise ValueError("zero triple")

    points = []
    seen = set()
    for x in elems:
        for y in elems:
            for z in elems:
                if x == y == z == zero:
                    continue
                if add(add(pw(x, p + 1), pw(y, p + 1)), pw(z, p + 1)) != zero:
                    continue
                key = normalize((x, y, z))
                if key not in seen:
                    seen.add(key)
                    points.append(key)

    lines = set()
    for a in elems:
        for b in elems:
            for c in elems:
                if a == b == c == zero:
                    continue
                lines.add(normalize((a, b, c)))

    blocks = []
    for a, b, c in lines:
        mask = 0
        cnt = 0
        for i, (x, y, z) in enumerate(points):
            if add(add(mul(a, x), mul(b, y)), mul(c, z)) == zero:
                mask |= 1 << i
                cnt += 1
        if cnt == p + 1:
            blocks.append(mask)
    return points, blocks


# ------------------------------------------------------------- searching


def max_dim_exact(n):
    """Exact maximum dimension of a triply even code of length ``n``.

    Backtracking over weight-8 vectors (a triply even code of length
    ``n <= 15`` has only weights 0 and 8, so a basis of weight-8 words
    exists whenever the code is nonzero).  The first vector is fixed
    by coordinate-permutation symmetry.  Feasible for ``n <= 12``.
    Returns ``(best_basis, nodes)``.
    """
    cands = [
        sum(1 << i for i in comb) for comb in itertools.combinations(range(n), 8)
    ]
    if not cands:
        return [], 0
    best = [cands[0]]
    nodes = [0]

    def dfs(start, cur):
        nodes[0] += 1
        if len(cur) > len(best):
            best.clear()
            best.extend(cur)
        for i in range(start, len(cands)):
            if len(cur) + (len(cands) - i) <= len(best):
                break
            if add_ok_independent(cur, cands[i]):
                cur.append(cands[i])
                dfs(i + 1, cur)
                cur.pop()

    dfs(1, [cands[0]])
    return best, nodes[0]


def greedy_dim(n, trials=40, pool=4000, seed=7):
    """Seeded greedy search for a large triply even code of length ``n``.

    Only weight-8 candidate words are tried, so this is a lower bound
    on the maximum dimension, never an upper bound.
    """
    rng = random.Random(seed)
    best = []
    for _ in range(trials):
        cur = []
        for _ in range(pool):
            v = sum(1 << i for i in rng.sample(range(n), 8))
            if add_ok_independent(cur, v):
                cur.append(v)
        if len(cur) > len(best):
            best = cur
    return best


def extensions_census(basis, n):
    """All vectors in F2^n that extend ``basis`` (maximality census).

    Feasible for ``n <= 16``.  Returns the list of extending vectors
    outside the code; empty means maximal.
    """
    code = set(codewords(basis))
    return [
        v for v in range(1 << n) if v not in code and add_ok(basis, v)
    ]


def extensions_by_weight(basis, n, weights):
    """Extending vectors of the given weights, outside the span.

    For lengths where a full census is too large but the weight
    classes that could extend (multiples of 8) are enumerable.
    """
    out = []
    for k in weights:
        for comb in itertools.combinations(range(n), k):
            v = sum(1 << i for i in comb)
            if add_ok_independent(basis, v):
                out.append(v)
    return out
