"""Benchmark tables for pazlength-lab (exact, standard library only).

Run:  python3 -m benchmarks.bench
"""

import itertools
import random
import time
from collections import Counter

from pazlength.core import (
    census_pairs,
    census_pairs_f2,
    diag_matrix,
    generating_pairs_n2_formula,
    matrix_unit,
    minpoly_degree,
    profile,
    profile_f2,
    random_pairs,
    rank,
    shift_matrix,
    to_tuple_f2,
    transpose_f2,
    word_count_bound,
)


def table(title):
    print(f"\n== {title} ==")


def main():
    t0 = time.time()

    table("1. Census n=2: generating pairs, ell and profile")
    for p in (2, 3, 5):
        ells, profs = census_pairs(2, p)
        print(f"  F{p}: generating {ells[2]}/{p**8} "
              f"({ells[2]/p**8:.4f}), profiles {dict(profs)}, "
              f"formula {generating_pairs_n2_formula(p)}")
    print(f"  formula predicts F7 {generating_pairs_n2_formula(7)}, "
          f"F11 {generating_pairs_n2_formula(11)} (census-verified p<=5)")

    table("2. Census n=3 over F2 (262144 ordered pairs)")
    ells, profs = census_pairs_f2(3)
    print(f"  ell distribution: {dict(sorted(ells.items(), key=lambda x: str(x[0])))}")
    for prof, c in sorted(profs.items()):
        print(f"  profile {prof}: {c}")

    table("3. n=3 F2: ell vs minimal-polynomial degrees and ranks")
    deg = [minpoly_degree(to_tuple_f2(a, 3), 3, 2) for a in range(512)]
    rk = [rank(to_tuple_f2(a, 3), 3, 2) for a in range(512)]
    mp, rks = Counter(), Counter()
    for A in range(512):
        for B in range(512):
            _, ell = profile_f2((A, B), 3)
            if ell is not None:
                mp[(ell, deg[A], deg[B])] += 1
                rks[(ell, rk[A], rk[B])] += 1
    print(f"  (ell, degA, degB): {sorted(mp.items())}")
    print(f"  (ell, rankA, rankB): {sorted(rks.items())}")

    table("4. Extremal family: cyclic shift + E11 (ell = 2n-2)")
    for p in (2, 3, 5):
        row = []
        for n in range(3, 11):
            dims, ell = profile((shift_matrix(n), matrix_unit(0, 0, n)), n, p)
            row.append(f"n={n}: ell={ell}")
        print(f"  F{p}: " + ", ".join(row))
    dims, _ = profile((shift_matrix(8), matrix_unit(0, 0, 8)), 8, 2)
    print(f"  n=8 dims {dims}, increments "
          f"{[dims[i+1]-dims[i] for i in range(len(dims)-1)]}")

    table("5. Diagonal + shift: quadratic growth, field-size effect")
    for n, p in ((4, 5), (5, 7), (6, 7), (7, 11), (9, 11)):
        dims, ell = profile(
            (diag_matrix(list(range(n)), n, p), shift_matrix(n)), n, p)
        print(f"  n={n} F{p} (p>n): ell={ell}, dims={dims}")
    for n, p in ((5, 5), (4, 3), (6, 5)):
        dims, ell = profile(
            (diag_matrix(list(range(n)), n, p), shift_matrix(n)), n, p)
        print(f"  n={n} F{p} (p<=n): ell={ell}, dims={dims}")

    table("6. Random pairs (seeded): typical ell is logarithmic")
    for n, p in ((4, 2), (5, 2), (6, 2), (8, 2), (6, 3)):
        ells, profs = random_pairs(n, p, 300, seed=20261225)
        top = profs.most_common(1)[0]
        print(f"  n={n} F{p}: ell {dict(sorted(ells.items(), key=lambda x: str(x[0])))}, "
              f"commonest profile {top[0]} x{top[1]}")

    table("7. One and three generators")
    cnt = Counter(profile_f2((A,), 3)[0][-1] for A in range(512))
    print(f"  single generator n=3 F2, final dim: {dict(sorted(cnt.items()))}")
    cnt = Counter(profile_f2(S, 2)[1]
                  for S in itertools.product(range(16), repeat=3))
    print(f"  triples n=2 F2 census ell: {dict(sorted(cnt.items(), key=lambda x: str(x[0])))}")
    rng = random.Random(7)
    cnt = Counter(profile_f2(tuple(rng.randrange(512) for _ in range(3)), 3)[1]
                  for _ in range(2000))
    print(f"  triples n=3 F2 sample2000 ell: {dict(sorted(cnt.items(), key=lambda x: str(x[0])))}")

    table("8. Invariances and ablation (census n=3 F2, unordered)")
    ident = sum(1 << (i * 3 + i) for i in range(3))
    aff, tra = Counter(), Counter()
    for A in range(512):
        for B in range(A, 512):
            _, ell = profile_f2((A, B), 3)
            if ell is None:
                continue
            aff[(ell, profile_f2((A ^ ident, B), 3)[1])] += 1
            tra[(ell, profile_f2((transpose_f2(A, 3), transpose_f2(B, 3)), 3)[1])] += 1
    print(f"  A -> A+I: {sorted(aff.items())}")
    print(f"  transpose both: {sorted(tra.items())}")
    rng = random.Random(11)
    cnt = Counter()
    for _ in range(3000):
        S = (to_tuple_f2(rng.randrange(512), 3),
             to_tuple_f2(rng.randrange(512), 3))
        cnt[(profile(S, 3, 2)[1], profile(S, 3, 2, empty=False)[1])] += 1
    print(f"  empty vs no-empty (sample3000): {sorted(cnt.items(), key=lambda x: str(x[0]))}")

    table("9. Counting bound vs extremal vs typical")
    for n in (2, 3, 4, 5, 6, 8, 10, 16):
        print(f"  n={n}: word-count bound {word_count_bound(n)}, "
              f"sharp bound 2n-2 = {2*n-2}, (3/sqrt2)n-2 = {3*n/2**0.5-2:.2f}")

    table("10. Field dependence of the same integer pair (n=3)")
    examples = [
        ((0, 0, 1, 1, 0, 0, 1, 1, 0), (0, 1, 1, 1, 0, 0, 0, 1, 0)),
        ((1, 0, 1, 1, 1, 1, 1, 1, 1), (1, 1, 0, 1, 0, 0, 0, 1, 1)),
        ((1, 1, 1, 0, 0, 0, 1, 0, 1), (0, 1, 0, 0, 1, 1, 1, 0, 1)),
        ((0, 0, 1, 0, 0, 0, 0, 0, 1), (1, 1, 0, 0, 1, 1, 1, 0, 1)),
    ]
    for A, B in examples:
        print(f"  A={A} B={B}: ell over F2/F3/F5 = "
              f"{[profile((A, B), 3, p)[1] for p in (2, 3, 5)]}")

    print(f"\ntotal {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
