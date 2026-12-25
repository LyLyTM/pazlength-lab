"""Exact laboratory for Paz's length conjecture on finite fields.

Definitions (from the abstract of arXiv:2612.41381, the only part read):
``S`` generates the full matrix algebra ``M_n(F)``; its length ``ell(S)``
is the least ``k`` such that products of at most ``k`` elements of ``S``,
including the empty product, span ``M_n(F)``.  The paper reports
``ell(S) <= (3/sqrt(2)) n - 2`` in general and the sharp bound
``ell(S) <= 2n - 2`` for ``n <= 33`` and odd ``n <= 43`` (author claims,
verified in Lean 4 according to the abstract; this lab does not
reproduce the proof).

Here ``F = F_p`` for a prime ``p`` and matrices are flat row-major
tuples of residues.  The word spaces ``W_k = span{words of length <= k}``
are computed exactly by incremental Gaussian elimination: only basis
vectors newly added at layer ``k`` are multiplied by the generators,
since ``W_{k+1} = W_k + W_k S`` and ``W_k = W_{k-1} + span(new_k)``.
"""

import itertools
import random
from collections import Counter


# ---------------------------------------------------------------- matrices
def identity(n):
    return tuple(1 if i == j else 0 for i in range(n) for j in range(n))


def mat_mul(A, B, n, p):
    return tuple(
        sum(A[i * n + k] * B[k * n + j] for k in range(n)) % p
        for i in range(n)
        for j in range(n)
    )


def transpose(A, n):
    return tuple(A[j * n + i] for i in range(n) for j in range(n))


def shift_matrix(n):
    """Cyclic shift: 1s on the superdiagonal and at (n-1, 0)."""
    return tuple(
        1 if j == (i + 1) % n else 0 for i in range(n) for j in range(n)
    )


def diag_matrix(vals, n, p):
    return tuple(vals[i] % p if i == j else 0 for i in range(n) for j in range(n))


def matrix_unit(i, j, n):
    M = [0] * (n * n)
    M[i * n + j] = 1
    return tuple(M)


def rank(A, n, p):
    rows = [list(A[i * n:(i + 1) * n]) for i in range(n)]
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, n) if rows[i][c] % p), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], -1, p)
        rows[r] = [x * inv % p for x in rows[r]]
        for i in range(n):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [(x - f * y) % p for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def minpoly_degree(A, n, p):
    """Degree of the minimal polynomial: dim span{I, A, A^2, ...}."""
    basis = {}
    cur = identity(n)
    deg = 0
    while True:
        v = list(cur)
        for piv in sorted(basis, reverse=True):
            if v[piv]:
                f = v[piv] * pow(basis[piv][piv], -1, p) % p
                v = [(x - f * y) % p for x, y in zip(v, basis[piv])]
        nz = [i for i, x in enumerate(v) if x]
        if not nz:
            return deg
        basis[max(nz)] = tuple(v)
        deg += 1
        cur = mat_mul(cur, A, n, p)


# ------------------------------------------------------------- word spaces
def profile(S, n, p, empty=True):
    """Return (dims, ell): dims[k] = dim W_k; ell None if S does not
    generate.  With empty=False, W_k spans words of length 1..k
    (ablation dropping the empty product)."""
    basis = {}

    def insert(v):
        v = list(v)
        for piv in sorted(basis, reverse=True):
            if v[piv]:
                f = v[piv] * pow(basis[piv][piv], -1, p) % p
                v = [(x - f * y) % p for x, y in zip(v, basis[piv])]
        nz = [i for i, x in enumerate(v) if x]
        if not nz:
            return None
        basis[max(nz)] = tuple(v)
        return tuple(v)

    if empty:
        insert(identity(n))
        dims = [1]
        frontier = [identity(n)]
    else:
        frontier = []
        for s in S:
            v = insert(s)
            if v:
                frontier.append(v)
        dims = [len(basis)]
    while len(basis) < n * n:
        new = []
        for m in frontier:
            for s in S:
                v = insert(mat_mul(m, s, n, p))
                if v:
                    new.append(v)
        if not new:
            return dims, None
        dims.append(len(basis))
        frontier = new
    return dims, (len(dims) - 1 if empty else len(dims))


def length(S, n, p):
    return profile(S, n, p)[1]


# ------------------------------------------------------- fast F2 bitmask
def mul_f2(A, B, n):
    """Matrices over F2 packed as ints, bit (i*n+j) = entry (i, j)."""
    brows = [(B >> (i * n)) & ((1 << n) - 1) for i in range(n)]
    C = 0
    for i in range(n):
        a = (A >> (i * n)) & ((1 << n) - 1)
        r = 0
        k = 0
        while a:
            if a & 1:
                r ^= brows[k]
            a >>= 1
            k += 1
        C |= r << (i * n)
    return C


def profile_f2(S, n):
    ident = sum(1 << (i * n + i) for i in range(n))
    basis = {}

    def insert(v):
        while v:
            piv = v.bit_length() - 1
            if piv in basis:
                v ^= basis[piv]
            else:
                basis[piv] = v
                return v
        return 0

    insert(ident)
    dims = [1]
    frontier = [ident]
    while len(basis) < n * n:
        new = []
        for m in frontier:
            for s in S:
                v = insert(mul_f2(m, s, n))
                if v:
                    new.append(v)
        if not new:
            return dims, None
        dims.append(len(basis))
        frontier = new
    return dims, len(dims) - 1


def to_tuple_f2(a, n):
    return tuple((a >> (i * n + j)) & 1 for i in range(n) for j in range(n))


def transpose_f2(a, n):
    return sum(((a >> (i * n + j)) & 1) << (j * n + i)
               for i in range(n) for j in range(n))


# ----------------------------------------------------------------- census
def census_pairs(n, p):
    """Exact census of ordered generating pairs over F_p (small n, p).

    Returns (ell_counter, profile_counter) over ordered pairs, using
    swap symmetry to halve the work."""
    mats = list(itertools.product(range(p), repeat=n * n))
    ells = Counter()
    profs = Counter()
    for i, A in enumerate(mats):
        for B in mats[i:]:
            mult = 1 if A == B else 2
            dims, ell = profile((A, B), n, p)
            ells[ell] += mult
            if ell is not None:
                profs[tuple(dims)] += mult
    return ells, profs


def census_pairs_f2(n):
    ells = Counter()
    profs = Counter()
    for A in range(1 << (n * n)):
        for B in range(A, 1 << (n * n)):
            mult = 1 if A == B else 2
            dims, ell = profile_f2((A, B), n)
            ells[ell] += mult
            if ell is not None:
                profs[tuple(dims)] += mult
    return ells, profs


def generating_pairs_n2_formula(p):
    """Number of ordered pairs generating M_2(F_p).

    Counting sketch (lab's own): a non-generating pair lies in a maximal
    subalgebra, either a Borel (conjugate of upper-triangular, p+1 of
    them, size p^3, pairwise intersections of size p^2, triple
    intersections = scalars) or a quadratic field subalgebra.  Inclusion
    -exclusion over the Borels gives (p+1)p^6 - (p(p+1)/2)p^4 +
    (p(p-1)/2)p^2 pairs; the pairs lying in a field subalgebra but in no
    Borel number p^2(p^2-1) * C(p,2).  Verified against the exact census
    for p = 2, 3, 5 (and p = 7 in exploration)."""
    return (
        p ** 8
        - (p + 1) * p ** 6
        + (p * (p + 1) // 2) * p ** 4
        - (p * (p - 1) // 2) * p ** 2
        - (p ** 3 * (p * p - 1) * (p - 1)) // 2
    )


def random_pairs(n, p, trials, seed):
    rng = random.Random(seed)
    ells = Counter()
    profs = Counter()
    for _ in range(trials):
        S = [tuple(rng.randrange(p) for _ in range(n * n)) for _ in range(2)]
        dims, ell = profile(S, n, p)
        ells[ell] += 1
        if ell is not None:
            profs[tuple(dims)] += 1
    return ells, profs


def word_count_bound(n, m=2):
    """Least k with 1 + m + ... + m^k >= n^2 (counting lower bound)."""
    total, k, term = 1, 0, 1
    while total < n * n:
        term *= m
        total += term
        k += 1
    return k
