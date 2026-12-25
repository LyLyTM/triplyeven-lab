"""Benchmark tables for triplyeven-lab.  Run: python3 -m benchmarks.bench"""

import itertools
import random
import time

from triplyeven.core import (
    add_ok,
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


def table(title):
    print(f"\n== {title} ==")


def main():
    start = time.time()

    table("1. Hermitian unital duals U_q^perp for q = 3, 5, 7")
    duals = {}
    for q in (3, 5, 7):
        points, blocks = hermitian_unital(q)
        dual = dual_basis(blocks, len(points))
        duals[q] = (points, blocks, dual)
        print(
            f"q={q}: points={len(points)} (q^3+1={q**3+1}) blocks={len(blocks)} "
            f"block wt={wt(blocks[0])} rank(U_q)={len(points)-len(dual)} "
            f"dim dual={len(dual)} (q^2-q+1={q*q-q+1}) "
            f"failures(w,p,t)={condition_failures(dual)} "
            f"triply={is_triply_even_basis(dual)}"
        )

    table("2. q=7 dual basis weights and random codewords")
    _, blocks7, dual7 = duals[7]
    print("basis weights:", sorted(wt(b) for b in dual7))
    rng = random.Random(1)
    bad = 0
    weights = []
    for _ in range(20000):
        x = 0
        for b in dual7:
            if rng.random() < 0.5:
                x ^= b
        weights.append(wt(x))
        bad += wt(x) % 8 != 0
    print(
        f"20000 random codewords: bad={bad} min wt={min(weights)} "
        f"max wt={max(weights)} mean={sum(weights)/len(weights):.1f}"
    )
    ext_blocks = sum(1 for b in blocks7 if add_ok(dual7, b))
    print(f"block incidence vectors that would extend U_7^perp: {ext_blocks}/2107")

    table("3. Shortening U_7^perp (paper: [q^3, q^2-q] = [343, 42])")
    for coord in (0, 1, 100, 343):
        short = shorten(dual7, coord)
        print(
            f"coord {coord}: dim={rank(short)} triply={is_triply_even_basis(short)}"
        )
    punc = puncture(dual7, 0)
    print(
        f"punctured instead: dim={rank(punc)} "
        f"failures={condition_failures(punc)}"
    )

    table("4. Reed-Muller RM(1,m) threshold")
    for m in range(2, 7):
        basis = rm1(m)
        line = f"m={m}: n={1<<m} dim={len(basis)} triply={is_triply_even_basis(basis)}"
        if m <= 5:
            line += f" enumerator={weight_enumerator(basis)}"
        print(line)

    table("5. Doubling doubly even codes")
    d16 = doubling(hamming84(), 8)
    print(
        f"[8,4] -> [16,{rank(d16)}] triply={is_triply_even_basis(d16)} "
        f"enumerator={weight_enumerator(d16)}"
    )
    basis16 = direct_sum([(hamming84(), 8)] * 2)
    d32 = doubling(basis16, 16)
    print(f"[16,8] direct sum -> [32,{rank(d32)}] triply={is_triply_even_basis(d32)}")
    basis24 = direct_sum([(hamming84(), 8)] * 3)
    d48 = doubling(basis24, 24)
    print(f"[24,12] direct sum -> [48,{rank(d48)}] triply={is_triply_even_basis(d48)}")
    print(
        "RM(2,4) ablation: triply="
        f"{is_triply_even_basis(rm2_4())} enumerator={weight_enumerator(rm2_4())}"
    )

    table("6. Maximum dimension: exact small n, greedy lower bounds")
    for n in (8, 12):
        best, nodes = max_dim_exact(n)
        print(f"n={n}: exact max dim={len(best)} (DFS nodes={nodes})")
    for n in (16, 20, 24, 28, 32, 40, 48):
        best = greedy_dim(n, trials=40)
        print(f"n={n}: greedy dim>={len(best)}")

    table("7. Maximality censuses")
    print(f"RM(1,4) [16,5]: extensions={len(extensions_census(rm1(4), 16))}")
    print(f"[8,1] all-ones: extensions={len(extensions_census([0xFF], 8))}")
    basis24t = direct_sum([(rm1(4), 16), ([0xFF], 8)])
    ext = extensions_by_weight(basis24t, 24, (8, 16, 24))
    print(f"RM(1,4)+[8,1] [24,6]: extensions of wt 8/16/24 = {len(ext)}")

    table("8. Ablations: which conditions carry the load")
    vs = [0x2957, 0x52D3, 0x3AE4]
    print(
        "pairwise-ok triple-odd example: pair intersections="
        f"{[wt(a & b) for a, b in itertools.combinations(vs, 2)]} "
        f"triple={wt(vs[0] & vs[1] & vs[2])} wt(sum)={wt(vs[0]^vs[1]^vs[2])}"
    )
    rng = random.Random(11)
    cnt = sum(
        is_triply_even_basis([rng.getrandbits(16) for _ in range(5)])
        for _ in range(20000)
    )
    print(f"random 5-generator bases in F2^16 that are triply even: {cnt}/20000")
    cnt8 = 0
    for _ in range(20000):
        basis = [
            sum(1 << i for i in rng.sample(range(16), 8)) for _ in range(5)
        ]
        cnt8 += is_triply_even_basis(basis)
    print(f"random weight-8 generator bases: {cnt8}/20000")

    table("9. Puncture vs shorten RM(1,4)")
    print(f"puncture: {weight_enumerator(puncture(rm1(4), 0))}")
    print(f"shorten:  {weight_enumerator(shorten(rm1(4), 0))}")

    table("10. Doubly even is not triply even")
    for name, basis in [
        ("Hamming [8,4]", hamming84()),
        ("3x Hamming [24,12]", basis24),
    ]:
        enum = weight_enumerator(basis)
        print(f"{name}: enumerator={enum}")

    print(f"\ntotal {time.time()-start:.1f}s")


if __name__ == "__main__":
    main()
