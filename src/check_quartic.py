"""Independent, standard-library-only replay of the A49 quartic certificate.

This file imports no generator, optimization library, or lookup table.
All decisions use integers.  Run: python3 -I -B src/check_quartic.py [quartic.json.gz]

The accompanying proof explains why the 153 highest-weight tests are enough.
Unlike the generator this checker uses the lower-unipotent orbit of a highest
weight tensor, no copy-swap reduction, and no zero-column deletion.
"""

import gzip
import json
import sys
from collections import defaultdict
from itertools import combinations, permutations, product
from itertools import combinations_with_replacement as multiset
from math import comb
from pathlib import Path


def need(ok, why):
    if not ok:
        raise ArithmeticError(why)


def sgn(t):
    return -1 if sum(a > b for a, b in combinations(t, 2)) % 2 else 1


I = (0, 1, 2, 3)
P = list(combinations(I, 2))
M = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))


def tensor(t):
    """Nonzero coefficients B_j(t) of the local invariant basis."""
    support = tuple(i for i in I if t[i])
    if not support:
        return {0: 1}
    if len(support) == 2 and t[support[0]] == t[support[1]]:
        return {1 + P.index(support): 1}
    if len(support) == 3 and len(set(t)) == 4:
        return {7 + t.index(0): sgn(tuple(t[i] for i in support))}
    if len(support) == 4:
        return {11 + k: 1 for k, (a, b, c, d) in enumerate(M) if t[a] == t[b] and t[c] == t[d]}
    return {}


B = {t: tensor(t) for t in product(I, repeat=4)}
unit = [next(t for t, v in B.items() if v == {j: 1}) for j in range(14)]
L = [1 << (3 * i) for i in range(14)]


def encode(seq):
    return sum(L[i] for i in seq)


def read(path):
    obj = json.loads(gzip.decompress(path.read_bytes()))
    need((obj["K"], obj["n"], obj["pure"]) == (25, 7, True), "wrong problem")
    # Reconstruct all orbit values in the invariant basis. Unspecified = zero.
    vals = {}
    for word, z in obj["moments"].items():
        w = [int(c, 16) for c in word]
        need(len(w) == 7 and max(w) < 14 and type(z) is int, "invalid entry")
        for perm in permutations(I):
            sig, code, weights = 1, 0, [0] * 4
            for j in w:
                t = tuple(unit[j][r] for r in perm)
                ((lab, f),) = B[t].items()
                sig *= f
                code += L[lab]
                for i in I:
                    weights[i] += bool(t[i])
            need(1 not in weights or not z, "weight-one purity")
            need(sum(weights) % 2 == 0 or not z, "odd reflection")
            need(vals.setdefault(code, sig * z) == sig * z, "copy permutation inconsistency")
    need(vals[7] > 0, "nonpositive normalization")
    return vals


def times(A, D):
    out = defaultdict(int)
    for u, v in A.items():
        for w, h in D.items():
            out[u + w] += v * h
    return {u: v for u, v in out.items() if v}


def sub(A, D):
    z = A.copy()
    for a, b in D.items():
        z[a] = z.get(a, 0) - b
    return {a: b for a, b in z.items() if b}


def all_products(iterable):
    y = {0: 1}
    for f in sorted(iterable, key=len):
        y = times(y, f)
    return y


def expand(F):
    """Coordinates of a real invariant tensor, verifying all 256 entries."""
    y = [F[t] for t in unit]
    need(
        all(sum(h * y[j] for j, h in v.items()) == F[t] for t, v in B.items()),
        "failed exact expansion",
    )
    return {L[j]: z for j, z in enumerate(y) if z}


# Each Pauli entry is encoded by a pair (real, imaginary); no floating point.
sigma = (
    ((1, 0), (0, 1)),
    ((0, 1), (1, 0)),
    ((0, "-i"), ("i", 0)),
    ((1, 0), (0, -1)),
)
gauss = {"-i": (0, -1), "i": (0, 1), 0: (0, 0), 1: (1, 0), -1: (-1, 0)}


def trace(t):
    r = s = 0
    for path in product((0, 1), repeat=4):
        a, b = 1, 0
        for k in I:
            c, d = gauss[sigma[t[k]][path[k]][path[(k + 1) % 4]]]
            a, b = a * c - b * d, a * d + b * c
        r += a
        s += b
    need(r % 2 == s % 2 == 0, "nonintegral normalized Pauli trace")
    return r // 2, s // 2


def kl_transforms():
    # Identity slot: e=0 everywhere. Single error slot: exactly one e!=0.
    # External tensor slots (e,a,c,d) select the Pauli coefficient a of X E X
    # and the multiplier x_c x_d. Both real and imaginary parts are checked.
    chi = {t: trace(t) for t in B}
    transforms = []
    for j in range(14):
        terms = []
        for channel in (0, 1):
            local = {}
            for p, q, c, d in B:
                local[p, q, c, d] = sum(
                    chi[p, e, q, a][channel] * B[e, a, c, d].get(j, 0) for e in I for a in I
                )
            terms.append(expand(local))
        transforms.append(terms)
    return transforms


def kl(vals):
    transforms = kl_transforms()
    off = [i for i, t in enumerate(unit) if not t[0]]
    on = [i for i, t in enumerate(unit) if t[0]]
    count = 0
    for mark in [()] + [(i,) for i in on]:
        for base in multiset(off, 7 - len(mark)):
            t = base + mark
            u, v = {0: 1}, {}
            for j in t:
                a, b = transforms[j]
                u, v = (
                    sub(times(u, a), times(v, b)),
                    sub(times(u, b), {k: -z for k, z in times(v, a).items()}),
                )
            lhs = 25 * sum(z * vals.get(k, 0) for k, z in u.items())
            rhs = 128 * vals.get(encode(t), 0)
            need(lhs == rhs and not sum(z * vals.get(k, 0) for k, z in v.items()), ("KL", t))
            count += 1
    return count


def spin_blocks():
    def vec(m, a, b):
        return [
            int(a == 0 and b == m),
            int(b == 0 and a == m),
            sgn((m, a, b)) if {m, a, b} == {1, 2, 3} else 0,
        ]

    def singlet(a, b):
        return [int(a == b == 0), int(a == b != 0)]

    D = [
        [expand({t: singlet(*t[:2])[i] * singlet(*t[2:])[j] for t in B}) for j in range(2)]
        for i in range(2)
    ]
    A = [
        [
            expand({t: sum(vec(m, *t[:2])[i] * vec(m, *t[2:])[j] for m in (1, 2, 3)) for t in B})
            for j in range(3)
        ]
        for i in range(3)
    ]
    S = expand(
        {
            (a, b, c, d): (
                3 * (a == c and b == d) + 3 * (a == d and b == c) - 2 * (a == b and c == d)
            )
            if a * b * c * d
            else 0
            for a, b, c, d in B
        }
    )
    return D, A, S


def wedge(A, k):
    ids = list(combinations(range(len(A)), k))

    def minor(rows, cols):
        v = defaultdict(int)
        for q in permutations(cols):
            for a, b in all_products(A[i][j] for i, j in zip(rows, q, strict=True)).items():
                v[a] += sgn(q) * b
        return {a: b for a, b in v.items() if b}

    return [[minor(i, j) for j in ids] for i in ids]


# Exponents stored as base-eight digits: 14 local labels, then four left and
# four right parameters. Total degree in each parameter never exceeds seven.
LEFT = 1 << 42
RIGHT = 1 << 54


def test(A, poly):
    out = defaultdict(int)
    for i, u in enumerate(poly):
        for j, v in enumerate(poly):
            for x, p in u.items():
                for y, q in v.items():
                    for k, z in A[i][j].items():
                        out[k + x * LEFT + y * RIGHT] += z * p * q
    return {a: b for a, b in out.items() if b}


def gram(f, vals):
    terms = defaultdict(int)
    ids = set()
    for key, z in f.items():
        i, j = (key // LEFT) % 4096, key // RIGHT
        ids.add(i)
        ids.add(j)
        terms[i, j] += z * vals.get(key % LEFT, 0)
    labs = sorted(ids)
    need(all(terms[i, j] == terms[j, i] for i in labs for j in labs), "asymmetry")
    return [[terms[i, j] for j in labs] for i in labs]


def psd(g):
    """Bareiss elimination. A zero pivot must have a zero remaining row."""
    prev = 1
    rank = 0
    for k, row in enumerate(g):
        p = row[k]
        need(p >= 0, "negative pivot")
        if p == 0:
            need(not any(row[k + 1 :]), "nonzero row at zero pivot")
            continue
        rank += 1
        for i in range(k + 1, len(g)):
            for j in range(i, len(g)):
                g[i][j], r = divmod(g[i][j] * p - row[i] * row[j], prev)
                need(r == 0, "nonexact Bareiss division")
        prev = p
    return rank


def positive(vals, kernels=None):
    D, A, S = spin_blocks() if kernels is None else kernels
    # Signed pairing of highest-weight representatives after acting on both
    # sides by independent lower unipotents: (1,u) and (1,x,y),(0,1,z).
    single2 = test(D, [{0: 1}, {1: 1}])
    pair2 = wedge(D, 2)[0][0]
    single3 = test(A, [{0: 1}, {8: 1}, {64: 1}])
    pair3 = test(wedge(A, 2), [{0: 1}, {512: 1}, {520: 1, 64: -1}])
    triple3 = wedge(A, 3)[0][0]
    nblocks = nrows = rank = 0
    for a in range(8):
        for b in range(4):
            for c in range(8):
                for d in range(4):
                    for e in range(3):
                        h = 7 - a - 2 * b - c - 2 * d - 3 * e
                        if h < 0:
                            continue
                        f = all_products(
                            [single2] * a
                            + [pair2] * b
                            + [single3] * c
                            + [pair3] * d
                            + [triple3] * e
                            + [S] * h
                        )
                        g = gram(f, vals)
                        try:
                            rank += psd(g)
                        except ArithmeticError as err:
                            raise ArithmeticError(("shape", a, b, c, d, e, h)) from err
                        nrows += len(g)
                        nblocks += 1
    return nblocks, nrows, rank


def mixed(vals):
    """Matrix Tr(X X_k spinflip(X) X_l)/128 evaluated by direct Pauli paths.

    This test is deliberately *not* assumed by the scalar degree-4 system.
    """
    chi = {t: trace(t) for t in B}
    poly = {}
    for v in (0, 1):
        h = expand({t: ((-1) ** bool(t[2])) * chi[t][v] for t in B})
        for label, z in h.items():
            i = L.index(label)
            _, b, _, d = unit[i]
            w = label + LEFT * bool(b) + RIGHT * bool(d)
            poly[w] = (z if v == 0 else 0, z if v == 1 else 0)
    partial = {0: (1, 0)}
    for _ in range(7):
        updated = defaultdict(lambda: (0, 0))
        for w, (s, t) in partial.items():
            for l, (p, q) in poly.items():
                a, b = updated[w + l]
                updated[w + l] = a + s * p - t * q, b + s * q + t * p
        partial = updated
    gram = [[0] * 8 for i in range(8)]
    for key, (z, imag) in partial.items():
        value = vals.get(key % LEFT, 0)
        need(imag * value == 0, "odd phase")
        gram[(key // LEFT) % 4096][key // RIGHT] += value * z
    return gram


def main():
    f = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).resolve().parents[1] / "certificates" / "quartic.json.gz"
    )
    v = read(f)
    print("normalization", v[7])
    print("weight numerators", [comb(7, w) * v.get(7 - w + w * 8, 0) for w in range(8)])
    tests, stats = kl(v), positive(v)
    need(tests == 2220 and stats == (153, 2856, 1173), "incomplete quartic replay")
    print("KL invariant tests", tests)
    print("highest-weight blocks, tested rows, positive pivots", *stats)
    g = mixed(v)
    from fractions import Fraction

    val = Fraction(g[0][0] + 7 * (g[2][0] + g[0][2]) + 49 * g[2][2], v[7])
    print("mixed witness for I+7 X_2:", val)
    need(val == Fraction(-131332233499, 3750000000000), "mixed cut")
    print("PASS: degree-four Pauli-coordinate pseudoexpectation. Not a code.")


if __name__ == "__main__":
    main()
