"""Second, independent verifier for the seven-qubit certificates.

No imports from the other checkers.  This route uses dual invariant tensors,
literal tuples (no bit packing), and highest-weight states of four qubits in
the computational basis.  In particular it never uses the Bell transform or
the conjugacy-class averaging of four-copy *physical* operators.

Run: python3 -I -B src/check_adversarial.py [directory_with_certificates]
Only the final, seeded coordinate tests are samples.  All arithmetic is exact.
"""

import gzip
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache, lru_cache
from itertools import combinations, permutations, product
from itertools import combinations_with_replacement as multisets
from math import comb, factorial, gcd, isqrt, lcm, prod
from pathlib import Path
from random import Random


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def unique(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "duplicate JSON key")
    return obj


def load(path):
    with gzip.open(path, "rt", encoding="ascii") as f:
        return json.load(f, object_pairs_hook=unique)


def inverse(matrix):
    """Exact inversion, with a pivot search in each column."""
    n = len(matrix)
    a = [list(map(Q, r)) + [Q(i == j) for j in range(n)] for i, r in enumerate(matrix)]
    for i in range(n):
        k = next(k for k in range(i, n) if a[k][i])
        a[i], a[k] = a[k], a[i]
        a[i] = [v / a[i][i] for v in a[i]]
        for j in range(n):
            if j != i and a[j][i]:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i], strict=True)]
    return [r[n:] for r in a]


def matmul(a, b):
    cols = list(zip(*b, strict=True))
    return [[sum(x * y for x, y in zip(r, c, strict=True)) for c in cols] for r in a]


def integral(a):
    scale = lcm(*(x.denominator for row in a for x in row))
    return [[int(x * scale) for x in row] for row in a]


def inertia(a):
    """Homogeneous Schur complements, divided by their full integer content."""
    require(
        all(list(r) == s for r, s in zip(zip(*a, strict=True), a, strict=True)), "not symmetric"
    )
    rank = 0
    while a:
        last = a.pop()
        d = last.pop()
        require(d >= 0, "negative Schur pivot")
        for r, t in zip(a, last, strict=True):
            require(r.pop() == t, "asymmetric Schur step")
        if not d:
            require(not any(last), "zero pivot on a nonzero row")
            continue
        rank += 1
        a = [
            [d * x - u * v for x, v in zip(r, last, strict=True)]
            for r, u in zip(a, last, strict=True)
        ]
        content = gcd(*(x for r in a for x in r))
        if content > 1:
            a = [[x // content for x in r] for r in a]
    return rank


# Local invariant tensors.  Use their full Gram inverse, including the
# nonorthogonal three-dimensional sector on four active slots.
SLOTS = (0, 1, 2, 3)
LABELS = tuple(range(14))
IDENTITY = (0,) * 7


def sign(t):
    return (-1) ** sum(x > y for x, y in combinations(t, 2))


def local_tensors():
    basis = [{(0, 0, 0, 0): 1}]
    for pair in combinations(SLOTS, 2):
        basis.append({tuple(j if i in pair else 0 for i in SLOTS): 1 for j in (1, 2, 3)})
    for i in SLOTS:
        basis.append({p[:i] + (0,) + p[i:]: sign(p) for p in permutations((1, 2, 3))})
    for k in (1, 2, 3):
        basis.append(
            {
                tuple(u if i in (0, k) else v for i in SLOTS): 1
                for u, v in product((1, 2, 3), repeat=2)
            }
        )
    return basis


BASIS = local_tensors()
ODD = tuple(int(7 <= j <= 10) for j in LABELS)
MASK = tuple(tuple(int(bool(j)) for j in next(iter(d))) for d in BASIS)
GRAM = [[sum(s * b.get(t, 0) for t, s in a.items()) for b in BASIS] for a in BASIS]
DUAL = [[30 * q for q in row] for row in inverse(GRAM)]
require(all(x.denominator == 1 for r in DUAL for x in r), "nonintegral local dual")
DUAL = [list(map(int, r)) for r in DUAL]
require(
    tuple(GRAM[i][i] for i in LABELS) == (1,) + (3,) * 6 + (6,) * 4 + (9,) * 3, "wrong kernel norms"
)


def dual_project(b):
    # b_j = i^(-epsilon_j) times the ordinary inner product with B_j.
    # Output: 30 times the coefficients in the i^epsilon_j B_j basis.
    return tuple(sum(x * y for x, y in zip(r, b, strict=True)) for r in DUAL)


def real_i(e):
    require(e % 2 == 0, "imaginary phase")
    return 1 if e % 4 == 0 else -1


def pauli(t):
    """Product of Pauli matrices as (phase exponent mod 4, Pauli label)."""
    e, p = 0, 0
    for a in t:
        if a and p and a != p:
            e += 1 if (p, a) in ((1, 2), (2, 3), (3, 1)) else -1
        p ^= a
    return e % 4, p


def rains():
    """Check a 22-term Pauli expansion of 16P by direct multiplication."""
    coeff = {IDENTITY: 3}
    for word, z in (("IZYYZ", 1), ("IXZZX", 1), ("IYXXY", -1), ("ZXYYX", 2), ("ZZZZZ", -2)):
        for k in range(5):
            p = tuple("IXYZ".index(x) for x in word[k:] + word[:k])
            coeff[p + (p[0],) * 2] = -z if p[0] == 2 else z
    require(128 * coeff[IDENTITY] == 24 * 16 and len(coeff) == 22, "Rains rank")
    errors = [IDENTITY] + [
        tuple(a if j == i else 0 for j in range(7)) for i in range(7) for a in (1, 2, 3)
    ]
    for err in errors:
        acc = defaultdict(int)
        for p, u in coeff.items():
            for q, v in coeff.items():
                exps, indices = zip(*(pauli(t) for t in zip(p, err, q, strict=True)), strict=True)
                e = sum(exps)
                acc[indices, e % 2] += u * v * real_i(e - e % 2)
        if err == IDENTITY:
            for p, u in coeff.items():
                acc[p, 0] -= 16 * u
        require(not any(acc.values()), "Rains sandwich")


@cache
def words(n):
    return tuple(multisets(LABELS, n))


def orbit_map():
    # Match whole signed tensors, not one distinguishing test tuple.
    index = {
        frozenset((t, s * z) for t, z in f.items()): (k, s)
        for k, f in enumerate(BASIS)
        for s in (1, -1)
    }
    actions = []
    for p in permutations(SLOTS):
        actions.append(
            [index[frozenset((tuple(t[i] for i in p), z) for t, z in f.items())] for f in BASIS]
        )
    orbit = {}
    for w in words(7):
        if w in orbit:
            continue
        hits = defaultdict(set)
        for action in actions:
            ids, signs = zip(*(action[i] for i in w), strict=True)
            hits[tuple(sorted(ids))].add(prod(signs))
        for t, signs in hits.items():
            orbit[t] = (w, sum(signs))
    require(len(orbit) == comb(20, 7), "incomplete orbit table")
    return orbit


def read_primal(data, orbit):
    require(data["n"] == 7 and data["K"] == 25 and data["pure"] is True, "wrong primal")
    base = {}
    for k, z in data["moments"].items():
        w = tuple(int(c, 16) for c in k)
        require(type(z) is int and orbit[w] == (w, 1), "noncanonical contraction")
        base[w] = z
    y = {}
    for w, (t, s) in orbit.items():
        z = s * base.get(t, 0)
        if z:
            weights = [sum(MASK[j][i] for j in w) for i in SLOTS]
            require(1 not in weights, "impure moment")
            y[w] = real_i(sum(ODD[j] for j in w)) * z
    require(y[IDENTITY] > 0, "normalization")
    return y


def marked_map(j):
    # Contract the sandwich with both the external and internal tensors.
    b = []
    for k in LABELS:
        value = 0
        for (e, a, c, d), u in BASIS[j].items():
            for p in SLOTS:
                q = p ^ e ^ a
                v = BASIS[k].get((p, q, c, d), 0)
                if v:
                    value += u * v * real_i(ODD[j] - ODD[k] + pauli((p, e, q, a))[0])
        b.append(value)
    row = dual_project(b)
    require(all(z % 30 == 0 for z in row), "sandwich matrix")
    return {(k,): z // 30 for k, z in enumerate(row) if z}


MARKED = [marked_map(i) for i in LABELS]


def add(target, poly, scale):
    for w, value in poly.items():
        target[w] += scale * value


def multiply(a, b):
    out = defaultdict(int)
    for t, u in a.items():
        for w, v in b.items():
            out[tuple(sorted(t + w))] += u * v
    return {k: x for k, x in out.items() if x}


def expand(parts):
    out = {(): 1}
    for term in parts:
        out = multiply(out, term)
    return out


def check_equations(rays):
    count = 0
    for w in words(7):
        if sum(MASK[i][0] for i in w) > 1:
            continue
        eq = expand(MARKED[i] for i in w)
        for y in rays:
            lhs = sum(v * y.get(t, 0) for t, v in eq.items())
            require(25 * lhs == 128 * y.get(w, 0), ("sandwich", w))
        count += 1
    require(count == 2220, "equation count")
    return count


def multinomial(term):
    return factorial(len(term)) // prod(factorial(m) for m in Counter(term).values())


def witness(y):
    # Tr(X B spinflip(X) B)/128; B = I + 7 X_2.  Count placements explicitly.
    row = dual_project(
        [
            sum(s * real_i(pauli(t)[0] - ODD[j]) * (-1) ** bool(t[2]) for t, s in d.items())
            for j, d in enumerate(BASIS)
        ]
    )
    total = 0
    for w, value in y.items():
        weights = (sum(MASK[j][i] for j in w) for i in (1, 3))
        coeff = prod({0: 1, 2: 7}.get(n, 0) for n in weights)
        if coeff:
            total += coeff * value * multinomial(w) * prod(row[j] for j in w)
    return Q(total, 30**7 * y[IDENTITY])


# Gram compressions.  Each matrix entry is a polynomial in site labels.  A
# column is antisymmetrized by taking a minor.  For equal column lengths fix
# the left ordering, sum over distinct orders on the right, and then account
# for the multiplicity on the left by a multinomial coefficient.
def minor(matrix, rows, cols):
    if not rows:
        return {(): 1}
    result = defaultdict(int)
    for k, j in enumerate(cols):
        rest = minor(matrix, rows[1:], cols[:k] + cols[k + 1 :])
        add(result, multiply(matrix[rows[0]][j], rest), (-1) ** k)
    return {t: v for t, v in result.items() if v}


def channels(matrices):
    out = []
    for a in matrices:
        for n in range(1, len(a) + 1):
            labels = list(combinations(range(len(a)), n))
            out.append([[minor(a, t, u) for u in labels] for t in labels])
    return out


def one(k, z=1):
    return {(k,): z}


def dual_channels():
    d = [[one(0), one(6)], [one(1), one(11)]]
    # Magnetic trace on 0b, b0, epsilon(b,.,.); use the sum and difference
    # in the first two channels.  Keep the phase of the last channel separate.
    a = [
        [one(5), one(4), one(7)],
        [one(3), one(2), one(8)],
        [one(9), one(10), {(12,): 1, (13,): -1}],
    ]
    k = [[1, 1, 0], [1, -1, 0], [0, 0, 1]]
    changed = []
    for row in k:
        line = []
        for col in k:
            p = defaultdict(int)
            for i, j in product(range(3), repeat=2):
                add(p, a[i][j], row[i] * col[j])
            line.append({t: z for t, z in p.items() if z})
        changed.append(line)
    return channels([d, changed, [[{(11,): -2, (12,): 3, (13,): 3}]]])


def primal_channels():
    it = iter(LABELS)
    return channels([[[one(next(it)) for _ in range(d)] for _ in range(d)] for d in (2, 3, 1)])


def pairing(kernels):
    @cache
    def ordered(k, u, v):
        if not u:
            return {(): 1}
        out = defaultdict(int)
        for j, z in enumerate(v):
            if j and z == v[j - 1]:
                continue
            sub = ordered(k, u[1:], v[:j] + v[j + 1 :])
            add(out, multiply(kernels[k][u[0]][z], sub), 1)
        return {t: w for t, w in out.items() if w}

    def pair(u, v):
        p = expand(ordered(k, a, b) for k, (a, b) in enumerate(zip(u, v, strict=True)) if a)
        scale = prod(multinomial(a) for a in u)
        return {t: z * scale for t, z in p.items()}

    return pair


def bases(shape):
    return [tuple(multisets(range(d), n)) for d, n in zip((2, 1, 3, 3, 1, 1), shape, strict=True)]


def dual(data, orbit):
    require(data["K"] == 26, "wrong dual")
    raw = defaultdict(int)
    for w, scale in data["eqs"]:
        require(type(scale) is int and sum(MASK[k][0] for k in w) <= 1, "invalid equation")
        e = sum(ODD[k] for k in w)
        for t, z in expand(MARKED[k] for k in w).items():
            exp = sum(ODD[k] for k in t) - e
            if not exp % 2:
                raw[t] += 26 * scale * real_i(exp) * z
        raw[tuple(sorted(w))] -= 128 * scale
    pair = pairing(dual_channels())
    rank, largest = 0, 0
    for ((a, b), (c, d, e), h), ids, lower in data["blocks"]:
        shape = (a - b, b, c - d, d - e, e, h)
        require(min(shape) >= 0 and sum((a, b, c, d, e, h)) == 7, "diagram")
        options = bases(shape)
        vectors, phase = [], []
        for entry in ids:
            it = iter(entry)
            label = [next(it) if n else 0 for n in shape]
            require(next(it, None) is None and min(label) >= 0, "basis vector")
            u = tuple(a[i] for a, i in zip(options, label, strict=True))
            vectors.append(u)
            phase.append(u[2].count(2) + len(u[3]) - u[3].count(0) + len(u[4]))
        n = len(vectors)
        require(len(lower) == n * (n + 1) // 2 and all(type(v) is int for v in lower), "packing")
        a = [
            [lower[max(i, j) * (max(i, j) + 1) // 2 + min(i, j)] for j in range(n)]
            for i in range(n)
        ]
        # Sum BOTH triangles: no implicit doubling of a cross term.
        for i, j in product(range(n), repeat=2):
            if a[i][j]:
                add(raw, pair(vectors[i], vectors[j]), a[i][j] * real_i(phase[j] - phase[i]))
        require(inertia(a) == n, "dual block not positive definite")
        rank += n
        largest = max(largest, n)
    residual = defaultdict(int)
    for w, value in raw.items():
        rep, s = orbit[w]
        residual[rep] += s * value
    c = residual.pop(IDENTITY)
    norm = sum(map(abs, residual.values()))
    b = norm * isqrt(max(GRAM[i][i] for i in LABELS)) ** 7 * 128**2
    ratio = Q(b, -(26**2) * c)
    stats = (len(data["eqs"]), len(data["blocks"]), largest, rank, c, norm)
    require(stats == (603, 236, 27, 1390, -2010691608708247, 26230725), "dual statistics")
    require(0 < ratio < Q(1, 1400), "residual")
    print("Independent dual (both triangles):", *stats, "ratio", ratio, flush=True)


# Solve for the logical inverse as a class function.  Check the resulting
# matrix on *all* pairs of permutation labels (not only distinct labels).
@cache
def cycle_type(p):
    seen, lengths = set(), []
    for i in range(len(p)):
        if i in seen:
            continue
        n = 0
        while i not in seen:
            seen.add(i)
            i = p[i]
            n += 1
        lengths.append(n)
    return tuple(sorted(lengths))


@cache
def weingarten(k, m):
    ps = list(permutations(range(m)))
    typ = [cycle_type(p) for p in ps]
    classes = list(dict.fromkeys(typ))
    rel = [[cycle_type(tuple(a.index(j) for j in b)) for b in ps] for a in ps]
    g = [[k ** len(t) for t in row] for row in rel]
    small = [
        [sum(z for z, t in zip(g[typ.index(u)], typ, strict=True) if t == v) for v in classes]
        for u in classes
    ]
    sol = {t: row[0] for t, row in zip(classes, inverse(small), strict=True)}
    den = lcm(*(q.denominator for q in sol.values()))
    w = [[int(den * sol[t]) for t in row] for row in rel]
    require(
        matmul(g, w) == [[den * int(p == r) for r in ps] for p in ps], "logical pairing inverse"
    )
    return ps, w, den


@cache
def entry(r, c):
    """One matrix element of a product of m Pauli matrices, padded to m=4.

    Each argument is a tuple of m bits.  Return the dual coordinates of
    the linear functional, scaled by 30, or zero for unequal magnetic weights.
    """
    if sum(r) != sum(c):
        return (0,) * 14
    scalar = []
    m = len(r)
    for k, f in enumerate(BASIS):
        total = 0
        for t, z in f.items():
            if any(t[m:]):
                continue
            exp = -ODD[k]
            for i, (a, b) in enumerate(zip(r, c, strict=True)):
                if (a ^ b) != int(t[i] in (1, 2)):
                    break
                if t[i] == 2:
                    exp += 1 + 2 * b
                if t[i] == 3:
                    exp += 2 * b
            else:
                total += z * real_i(exp)
        scalar.append(total)
    return dual_project(scalar)


def highest():
    """Maximum-magnetic-weight vectors of four spin-1/2 particles.

    At weight two take products of two singlets, at weight one take
    differences, at weight zero use 0000.  No Bell matrices are needed.
    """

    def ket(*active):
        return tuple(int(i in active) for i in SLOTS)

    singlets = []
    for a, b in ((1, 2), (2, 1)):
        singlets.append({ket(0, b): 1, ket(a, 3): 1, ket(0, 3): -1, ket(a, b): -1})
    vectors = [{ket(i): 1, ket(3): -1} for i in range(3)]
    return [singlets, vectors, [{ket(): 1}]]


def physical(s, b, p):
    """Direct local forms on 4 physical qubits: s pairs, b barred survivors.

    A contracted pair gives P_ij P_lk.  On a barred index J=iY acts by a
    bit complement and a sign; transpose only surviving barred positions.
    p is the physical permutation on the 4-2s surviving positions.
    """
    rows = []
    for spin in highest():
        for left, right in product(spin, repeat=2):
            out = [0] * 14
            for r, u in left.items():
                for c, v in right.items():
                    x, y = list(r), list(c)
                    z = u * v
                    for i in list(range(1, 2 * s, 2)) + list(range(4 - b, 4)):
                        z *= (-1) ** (x[i] + y[i])
                        x[i], y[i] = 1 - x[i], 1 - y[i]
                    for i in range(4 - b, 4):
                        x[i], y[i] = y[i], x[i]
                    row, col = [], []
                    for j in range(0, 2 * s, 2):
                        row.extend([x[j], y[j + 1]])
                        col.extend([x[j + 1], y[j]])
                    row.extend(x[2 * s :])
                    col.extend(y[2 * s + i] for i in p)
                    for j, a in enumerate(entry(tuple(row), tuple(col))):
                        out[j] += z * a
            rows.append(out)
    return rows


@cache
def gather(n):
    pos = {w: i for i, w in enumerate(words(n))}
    return [[pos[tuple(sorted(w + (j,)))] for w in words(n - 1)] for j in LABELS]


def contract(x, edges):
    """Apply one covector to a symmetric tensor, with one value per word."""
    a, ids = edges[0]
    out = [x[i] for i in ids] if a == 1 else [a * x[i] for i in ids]
    for z, ids in edges[1:]:
        if z == 1:
            out = [t + x[i] for t, i in zip(out, ids, strict=True)]
        elif z == -1:
            out = [t - x[i] for t, i in zip(out, ids, strict=True)]
        else:
            out = [t + z * x[i] for t, i in zip(out, ids, strict=True)]
    return out


def transfer(a, values):
    # Depth-first traversal of the sorted output words.  At each node the
    # unfilled suffix is a symmetric tensor on one fewer site.
    links = {
        n: [[(z, gather(n)[i]) for i, z in enumerate(row) if z] for row in a] for n in range(1, 8)
    }
    out = []

    def visit(n, start, x):
        if n == 0:
            out.append(x[0])
        else:
            for j in range(start, 14):
                visit(n - 1, j, contract(x, links[n][j]))

    visit(7, 0, values)
    require(len(out) == len(words(7)), "incomplete symmetric power")
    return out


def reduced(x):
    d = gcd(*x)
    require(d > 0, "empty Gram family")
    return {w: z // d for w, z in zip(words(7), x, strict=True) if z}


def distinct(values):
    """Take every physical permutation individually, including the 2+0 swap."""
    result = [reduced(transfer(physical(2, 0, ()), values))]
    ps, w, _ = weingarten(25, 2)
    for b in (0, 1):
        m = [0] * len(values)
        for p, coeff in zip(ps, w[0], strict=True):
            terms = transfer(physical(1, b, p), values)
            m = [v + coeff * z for v, z in zip(m, terms, strict=True)]
        result.append(reduced(m))
    ps, w, _ = weingarten(25, 4)
    plain = physical(0, 0, ps[0])
    inv = inverse(plain)
    transforms = [matmul(physical(0, b, ps[0]), inv) for b in (1, 2)]
    source = transfer(plain, values)
    target = [0] * len(values)
    for p, coeff in zip(ps, w[0], strict=True):
        op = physical(0, 0, p)
        change = matmul(op, inv)
        require(all(x.denominator == 1 for row in change for x in row), "permutation action")
        for b, t in enumerate(transforms, 1):
            require(matmul(t, op) == physical(0, b, p), "partial transpose does not intertwine")
        v = transfer(integral(change), source)
        target = [x + coeff * z for x, z in zip(target, v, strict=True)]
    result.append(reduced(target))
    for t in transforms:
        result.append(reduced(transfer(integral(t), target)))
    return result


def diagrams():
    def partitions(n, k, cap=7):
        if not k:
            if not n:
                yield ()
        else:
            for a in range(min(n, cap) + 1):
                for sub in partitions(n - a, k - 1, a):
                    yield (a,) + sub

    def specht(part):
        hooks = prod(
            r - j + sum(s > j for s in part[i + 1 :]) for i, r in enumerate(part) for j in range(r)
        )
        return factorial(sum(part)) // hooks

    total = 0
    for i in range(8):
        for j in range(8 - i):
            h = 7 - i - j
            for p in partitions(i, 2):
                for q in partitions(j, 3):
                    a, b = p[0] - p[1], p[1]
                    c, d, e = q[0] - q[1], q[1] - q[2], q[2]
                    dim = (a + 1) * (c + 1) * (d + 1) * (c + d + 2) // 2
                    total += comb(7, i) * comb(7 - i, j) * 3**j * 5**h * specht(p) * specht(q) * dim
                    yield (a, b, c, d, e, h), dim
    require(total == 16**7, "missing physical dimension")


def monomials(basis):
    # A different big-cell parameterization: (1,x,y+xz), (0,1,z).
    # Their wedge has coordinates (1,z,-y), not (1,z,xz-y).
    out = defaultdict(dict)
    for i, (singles, _, v, w, _, _) in enumerate(basis):
        m, n = v.count(2), w.count(2)
        for t in range(m + 1):
            label = (singles.count(1), v.count(1) + t, m + n - t, w.count(1) + t)
            out[label][i] = (-1) ** n * comb(m, t)
    return list(out.values())


def primal_psd(y):
    families = distinct([y.get(w, 0) for w in words(7)])
    pair = pairing(primal_channels())
    ranks = [0] * 6
    rows = blocks = 0
    for shape, dim in diagrams():
        basis = list(product(*bases(shape)))
        poly = monomials(basis)
        # Verify that the orbit actually spans the expected GL module.
        orbit_gram = [[sum(x * j.get(k, 0) for k, x in i.items()) for j in poly] for i in poly]
        require(inertia(orbit_gram) == dim, ("orbit rank", shape))
        entries = [[pair(u, v) for v in basis] for u in basis]
        for j, moments in enumerate(families):
            full = [
                [sum(z * moments.get(t, 0) for t, z in p.items()) for p in line] for line in entries
            ]
            gram = [
                [sum(x * y * full[i][k] for i, x in u.items() for k, y in v.items()) for v in poly]
                for u in poly
            ]
            ranks[j] += inertia(gram)
        rows += len(poly)
        blocks += 1
    require(blocks == 153 and ranks == [1173, 2326, 2288, 2480, 2318, 2282], "family ranks")
    print(
        "Four-qubit highest weights: dimension",
        16**7,
        "blocks",
        6 * blocks,
        "rows",
        6 * rows,
        "ranks",
        *ranks,
        flush=True,
    )


# The tests below evaluate actual coordinate monomials.  They do not read a
# reduced Gram matrix; in particular they include coincident logical labels.
def projector_entries(y):
    raw = [y.get(w, 0) for w in words(7)]
    layers = [lambda _: raw]

    def layer(n, previous, size):
        @lru_cache(size)
        def get(key):
            x = previous(key[:-1])
            return contract(x, [(z, gather(n)[i]) for i, z in enumerate(key[-1]) if z])

        return get

    for n, limit in zip(range(7, 0, -1), (48, 64, 96, 144, 400, 1000, 10000), strict=True):
        layers.append(layer(n, layers[-1], limit))

    @lru_cache(32768)
    def numerator(r, c):
        forms = []
        for j in range(7):
            a = tuple((x >> j) & 1 for x in r)
            b = tuple((x >> j) & 1 for x in c)
            f = entry(a, b)
            if not any(f):
                return 0
            forms.append(f)
        key = tuple(sorted(forms, reverse=True))
        return layers[-1](key)[0] * 25 ** len(r)

    return numerator, [y[IDENTITY] * 30**7 * 128**m for m in range(5)]


def impure_entries():
    # Genuine rank-four detector: (|x>+|complement(x)>)/sqrt(2) for
    # even 4-bit strings modulo complementation, tensored with |000>.
    # The last three Z errors compress to +I, NOT zero.
    def numerator(r, c):
        return int(
            all(
                x < 16 and x.bit_count() % 2 == 0 and y in (x, x ^ 15)
                for x, y in zip(r, c, strict=True)
            )
        )

    return numerator, [2**m for m in range(5)]


def encoding(k, physical_data):
    numerator, den = physical_data

    @cache
    def weights(a, b):
        ps, w, scale = weingarten(k, len(a))
        choices = [j for j, p in enumerate(ps) if tuple(b[i] for i in p) == a]
        return tuple(sum(w[i][j] for j in choices) for i in range(len(ps))), scale

    @lru_cache(32768)
    def terms(r, c):
        ps = weingarten(k, len(r))[0]
        return tuple(numerator(r, tuple(c[i] for i in p)) for p in ps)

    def evaluate(unbarred, barred):
        if len(unbarred) != len(barred):
            return Q(0)
        if not unbarred:
            return Q(1)
        r, a = zip(*unbarred, strict=True)
        c, b = zip(*barred, strict=True)
        if sorted(a) != sorted(b):
            return Q(0)
        v, scale = weights(a, b)
        return Q(sum(x * y for x, y in zip(v, terms(r, c), strict=True)), den[len(r)] * scale)

    return evaluate


def real_gram(evaluate):
    # Products of real and imaginary parts, with mixed parity, repeated and
    # distinct labels, and both small and large physical/logical indices.
    rng = Random(490725)
    x, y = (0, 0, 0), (0, 0, 1)
    basis = [()]
    for d in range(1, 5):
        basis.extend([(x,) * (d - j) + (y,) * j for j in range(d + 1)])
        for _ in range(5):
            basis.append(
                tuple(
                    (rng.choice((0, 1, 3, 7, 127)), rng.choice((0, 1, 2, 24)), rng.randrange(2))
                    for _ in range(d)
                )
            )
    for ids in [(0, 1, 2, 24), (0, 0, 1, 1), (1, 0, 1, 0)]:
        for imag in [(0, 1, 0, 1), (1, 0, 1, 0), (0, 0, 0, 0)]:
            basis.append(tuple(zip((0, 3, 5, 6), ids, imag, strict=True)))

    @cache
    def product_moment(t):
        if len(t) % 2:
            return Q(0)
        n = sum(im for _, _, im in t)
        z = Q(0)
        for subset in combinations(range(len(t)), len(t) // 2):
            a = tuple(v[:2] for i, v in enumerate(t) if i in subset)
            b = tuple(v[:2] for i, v in enumerate(t) if i not in subset)
            s = (-1) ** sum(v[2] for i, v in enumerate(t) if i not in subset)
            z += s * evaluate(a, b)
        if n % 2:
            require(z == 0, "nonreal expectation on a real product")
            return Q(0)
        return real_i(-n) * z / 2 ** len(t)

    gram = [[product_moment(tuple(sorted(u + v))) for u in basis] for v in basis]
    require(gram[0][0] == 1 and gram[1][1] == gram[2][2] == Q(1, 256), "real normalization")
    a = integral(gram)
    off = sum(bool(a[i][j]) for i, j in combinations(range(len(a)), 2))
    require(off > 20, "inactive cross-term test")
    for _ in range(128):
        w = [rng.randrange(-5, 6) for _ in a]
        w[-1] = 1
        require(
            sum(u * v * z for u, row in zip(w, a, strict=True) for v, z in zip(w, row, strict=True))
            > 0,
            "real square",
        )
    print(
        "Raw Re/Im Gram: size",
        len(a),
        "rank",
        inertia(a),
        "nonzero cross terms",
        off,
        "seeded quartic squares 128",
        flush=True,
    )


def ideals(k, evaluate):
    """Direct multiplication by all Pauli types; no projector ideal rewrite."""
    tests = nonzero = scalar = 0
    for bit, kind in [(-1, 0)] + list(product(range(7), (1, 2, 3))):
        flip = 1 << bit if kind in (1, 2) else 0
        # The global factor i for Y is immaterial for checking zero.
        signs = [-1 if kind in (2, 3) and x & (1 << bit) else 1 for x in range(128)]
        for m, j in product(range(4), (0, 1)):
            # Counterbalance the (0,j) insertion so that results cannot be
            # explained just by the diagonal logical torus selection rule.
            u = [(3 ^ flip, 0), (0, 1), (5, 2)][:m]
            v = [(3, j), (0, 1), (5, 2)][:m]
            g = evaluate(u, v)

            def inserted(a, b, u=u, v=v, flip=flip, signs=signs):
                return [
                    z * evaluate(u + [(x, b)], v + [(x ^ flip, a)]) for x, z in enumerate(signs)
                ]

            parts = inserted(0, j)
            h = sum(parts)
            nonzero += int(any(parts) and not h)
            if not kind:
                require(h == (g if not j else 0), "isometry insertion")
            else:
                trace = sum(sum(inserted(i, i)) for i in range(k)) if not j else 0
                require(k * h == trace, "general Pauli insertion")
                if k == 25:
                    require(h == 0, "pure Pauli insertion")
                else:
                    fixed = bit >= 4 and kind == 3 and not j
                    require(h == (g if fixed else 0), "impure control")
                    scalar += int(h != 0)
            tests += 1
    require(nonzero > 0 and scalar == (0 if k == 25 else 12), "empty ideal test")
    print(
        "Raw ideal products K =",
        k,
        "tests",
        tests,
        "nontrivial cancellations",
        nonzero,
        "nonzero Pauli scalars",
        scalar,
        flush=True,
    )


def order_counts():
    # Independent stars-and-bars enumeration for the prime power loops.
    cutoff = isqrt(9**9 // 4**8)
    require(cutoff == 76, "determinant cutoff")
    orders = {9, 16} | {
        q for q in range(3, cutoff + 1) if all(q % d for d in range(2, isqrt(q) + 1))
    }
    count = sum(
        comb(q // 2 + h - 2, h - 1)
        for q in orders
        for h in range(1, 8)
        if q * q * 4 ** (h + 1) <= (h + 2) ** (h + 2)
    )
    other = 0
    for a in multisets(range(7), 7):
        if sum(x % 2 for x in a) >= 2 and sum(x % 3 != 0 for x in a) >= 6:
            require(any(gcd(x, 12) == 1 for x in a), "no order-12 unit")
            other += int(1 in a)
    require(other == 233 and count + other == 15792961, "tuple count")
    require(
        Q(400, 37**2) + Q(100, 17**2) < Q(2, 3) and Q(2, 8) + Q(2, 5) < Q(2, 3),
        "support-four trace bounds",
    )
    print("Independent count: prime powers", count, "order 12", other, "total", count + other)


def main(directory):
    rains()
    orbit = orbit_map()
    old, y = [
        read_primal(load(directory / (k + ".json.gz")), orbit) for k in ("quartic", "logical-eight")
    ]
    count = check_equations([old, y])
    w0, w1 = witness(old), witness(y)
    require(w0 == Q(-131332233499, 3750000000000) and w1 > 0, "witness control")
    print(
        "Rank-24 projector: PASS; equations per ray", count, "mixed witnesses", w0, w1, flush=True
    )
    dual(load(directory / "general-26.json.gz"), orbit)
    order_counts()
    primal_psd(y)
    f = encoding(25, projector_entries(y))
    real_gram(f)
    ideals(25, f)
    ideals(4, encoding(4, impure_entries()))
    print("PASS: independent tensor, coordinate and arithmetic checks.")


if __name__ == "__main__":
    main(
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).resolve().parents[1] / "certificates"
    )
