"""Independent integer replay of the unrestricted rank-26 separator.

Run python3 -I -B src/check_dual.py. No numerical or generation dependencies.
In particular NO moment containing a weight-one Pauli is set to zero.
"""

import gzip
import json
import sys
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations
from itertools import combinations_with_replacement as cwr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_quartic as ck  # noqa: E402

I, L, need = ck.I, ck.L, ck.need


def signed_map():
    # Orbit identification by evaluating each local tensor at test tuples.
    group = [
        [next(iter(ck.B[tuple(t[i] for i in p)].items())) for t in ck.unit] for p in permutations(I)
    ]
    lookup = {}
    for w in cwr(range(14), 7):
        if ck.encode(w) in lookup:
            continue
        hits = set()
        for perm in group:
            u = 0
            sign = 1
            for j in w:
                k, t = perm[j]
                u += L[k]
                sign *= t
            hits.add((u, sign))
        conflict = len(hits) != len({u for u, s in hits})
        for u, s in hits:
            lookup[u] = (ck.encode(w), 0 if conflict else s)
    need(len(lookup) == 77520, "missing words")
    return lookup


def spin_factors():
    D, A, S = ck.spin_blocks()
    change = ((1, 1, 0), (1, -1, 0), (0, 0, 1))

    def transformed(i, j):
        out = defaultdict(int)
        for u in range(3):
            for v in range(3):
                for m, z in A[u][v].items():
                    out[m] += change[i][u] * change[j][v] * z
        return {m: z for m, z in out.items() if z}

    B = [[transformed(i, j) for j in range(3)] for i in range(3)]
    return D, ck.wedge(D, 2), B, ck.wedge(B, 2), ck.wedge(B, 3), [[S]]


FACTORS = spin_factors()


@lru_cache(None)
def sym(h, u, v):
    # Coefficient of l^u r^v in (l^T M r)^n, via deletion of the first
    # row and column letter. u and v are sorted multisets, not powers.
    if not u:
        return {0: 1}
    out = defaultdict(int)
    for i in set(u):
        a = u.index(i)
        for j in set(v):
            b = v.index(j)
            F = sym(h, u[:a] + u[a + 1 :], v[:b] + v[b + 1 :])
            for m, z in ck.times(FACTORS[h][i][j], F).items():
                out[m] += z
    return {m: z for m, z in out.items() if z}


def modes(shape, basis):
    (a, b), (c, d, e), h = shape
    need(7 == a + b + c + d + e + h and a >= b >= 0 and c >= d >= e >= 0 and h >= 0, "bad diagram")
    factors = []
    for k, n in enumerate((a - b, b, c - d, d - e, e, h)):
        if n:
            factors.append((k, tuple(cwr(range(len(FACTORS[k])), n))))
    words = []
    for w in basis:
        need(len(w) == len(factors), "bad vector")
        ex = 0
        z = []
        for (k, labels), j in zip(factors, w, strict=True):
            need(type(j) is int and 0 <= j < len(labels), "symbol")
            v = labels[j]
            if 2 <= k <= 4:
                wedge = list(combinations(range(3), k - 1))
                ex += sum(2 in wedge[i] for i in v)
            z.append((k, v))
        words.append((ex, z))
    return words


def main(path):
    data = json.loads(gzip.decompress(path.read_bytes()))
    need(data["K"] == 26, "wrong rank")
    local = ck.kl_transforms()
    coeff = defaultdict(int)
    for t, z in data["eqs"]:
        need(type(z) is int and len(t) == 7 and all(0 <= i < 14 for i in t), "bad multiplier")
        need(sum(ck.unit[i][0] != 0 for i in t) <= 1, "not a one-site test")
        u, v = {0: 1}, {}
        for j in t:
            a, b = local[j]
            u, v = (
                ck.sub(ck.times(u, a), ck.times(v, b)),
                ck.sub(ck.times(u, b), {k: -c for k, c in ck.times(v, a).items()}),
            )
        for k, y in u.items():
            coeff[k] += 26 * z * y
        coeff[ck.encode(t)] -= 128 * z
    rank = 0
    largest = 0
    for shape, basis, entries in data["blocks"]:
        words = modes(shape, basis)
        n = len(words)
        largest = max(largest, n)
        need(len(entries) == n * (n + 1) // 2, "wrong PSD shape")
        G = [[0] * n for _ in words]
        it = iter(entries)
        for i, (m, left) in enumerate(words):
            for j, (p, right) in enumerate(words[: i + 1]):
                z = next(it)
                need(type(z) is int and (p - m) % 2 == 0, "bad coefficient or phase")
                G[i][j] = G[j][i] = z
                if not z:
                    continue
                w = z * (2 if i != j else 1) * (-1 if (p - m) % 4 else 1)
                v = ck.all_products(
                    sym(k, x, y) for (k, x), (_, y) in zip(left, right, strict=True)
                )
                for t, y in v.items():
                    coeff[t] += w * y
        r = ck.psd(G)
        need(r == n, "not positive definite")
        rank += r
    lookup = signed_map()
    combined = defaultdict(int)
    for k, z in coeff.items():
        representative, sign = lookup[k]
        combined[representative] += sign * z
    constant = combined.pop(7)
    l1 = sum(map(abs, combined.values()))
    # |T| <= 3^7 (128/26)^2 by the moment trace and the local tensor
    # Frobenius norms.  This is an exact estimate, not a tolerance.
    need(26**2 * constant + 1400 * 128**2 * 3**7 * l1 < 0, "residual is not strictly below 1/1400")
    print(
        "equalities, PSD blocks, largest block, positive pivots",
        len(data["eqs"]),
        len(data["blocks"]),
        largest,
        rank,
    )
    print("constant, residual l1", constant, l1)
    print("residual budget / separation", Fraction(128**2 * 3**7 * l1, -(26**2) * constant))
    print("PASS: unrestricted K=26, no purity, one degree-four separator.")


if __name__ == "__main__":
    main(
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).resolve().parents[1] / "certificates" / "general-26.json.gz"
    )
