"""Independent integer checks of the rank-25 order-eight isometry functional.

Run `python3 -I -B src/check_lift.py`.  Only the standard library and sibling
check_quartic.py are used. No generator, package, numerical solver or cached table.
Local operations are constructed on the computational basis; the logical
Gram inverse is computed by rational elimination on all 24 permutations.
"""

import sys
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement as cwr
from itertools import permutations, product
from math import gcd, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_quartic as ck  # noqa: E402

need, L, I = ck.need, ck.L, ck.I
K, D = 25, 128
PERMS = list(permutations(I))
EPS = [int(7 <= i < 11) for i in range(14)]


def factor(e):
    need(e % 2 == 0, "unexpected imaginary coefficient")
    return -1 if e % 4 else 1


def action(op, state):
    """Computational-basis action, with the phase in powers of i."""
    exp = 0
    target = []
    for a, b in zip(op, state, strict=True):
        if a in (2, 3):
            exp += 2 * b + int(a == 2)
        target.append(b ^ int(a in (1, 2)))
    return tuple(target), exp


@lru_cache(None)
def basis(a):
    # vec(sigma_a iY), before division by sqrt(2).
    result = {}
    for state, e in [((0, 1), 0), ((1, 0), 2)]:
        target, r = action((a, 0), state)
        result[target] = e + r
    return result


@lru_cache(None)
def bell(p, r, a, c):
    exps = []
    for u, z in basis(r).items():
        v, y = action((a, c), u)
        if v in basis(p):
            exps.append((z + y - basis(p)[v]) % 4)
    if len(exps) == 2 and exps[0] == exps[1]:
        return exps[0]
    need(not exps or (len(exps) == 2 and (exps[0] - exps[1]) % 4 == 2), "Bell entry")
    return None


def kernels():
    it = iter(L)
    f, g, h = [[[{next(it): 1} for _ in range(d)] for _ in range(d)] for d in (2, 3, 1)]
    return f, g, h[0][0]


def local(kind):
    """Raw Pauli contractions to normalized multiplicity blocks.

    The epsilon channel in the spin-one multiplicity space is multiplied
    by i. The raw contraction B_j carries the phase i^EPS[j].
    """
    diag, vec, sym = ck.spin_blocks()
    output = []
    for block in (diag, vec, [[sym]]):
        for u, row in enumerate(block):
            for v, coeff in enumerate(row):
                coeffs = {t: sum(coeff.get(L[j], 0) * b for j, b in ck.B[t].items()) for t in ck.B}
                form = {}
                for t in ck.B:
                    a, b, c, d = t
                    odd = sum(x != 0 for x in t) % 2
                    z = 0
                    for (p, q, r, s), w in coeffs.items():
                        if not w:
                            continue
                        l = bell(p, r, a, c) if kind == "op" else (0 if (a, c) == (p, r) else None)
                        m = bell(q, s, b, d) if kind != "mom" else (0 if (b, d) == (q, s) else None)
                        if l is not None and m is not None:
                            z += w * factor(l + m + (v == 2) - (u == 2) - odd)
                    form[t] = z
                # For a noninvariant tuple, cancellation could instead
                # take place in the opposite phase. Verify all entries.
                polynomial = ck.expand(form)
                output.append(tuple(polynomial.get(j, 0) for j in L))
    return output


def cycles(p):
    active = set(I)
    lengths = []
    while active:
        i = min(active)
        size = 0
        while i in active:
            active.remove(i)
            size += 1
            i = p[i]
        lengths.append(size)
    return tuple(sorted(lengths))


def inverse_column():
    # Independently invert [K^#cycles(p^-1 q)] on the identity column.
    G = [[K ** len(cycles(tuple(p.index(q[i]) for i in I))) for q in PERMS] for p in PERMS]
    E = [[Fraction(e) for e in r] + [Fraction(i == 0)] for i, r in enumerate(G)]
    for i, r in enumerate(E):
        need(r[i] > 0, "Gram pivot")
        E[i] = [x / r[i] for x in r]
        for j, s in enumerate(E):
            if i != j:
                E[j] = [x - s[i] * y for x, y in zip(s, E[i], strict=True)]
    u = [r[-1] for r in E]
    need(
        all(sum(a * b for a, b in zip(x, u, strict=True)) == (i == 0) for i, x in enumerate(G)),
        "Gram inverse",
    )
    central = {}
    for p, z in zip(PERMS, u, strict=True):
        need(central.setdefault(cycles(p), z) == z, "not central")
    return central


def slot_permutation(p):
    """2^(4-#cycles) times a local right product by a permutation matrix."""
    r = len(cycles(p))
    U = [[0] * 14 for _ in range(14)]
    for a, output in ck.B.items():
        if not output:
            continue
        for j, t in enumerate(ck.unit):
            for u in product(range(2), repeat=4):
                v, m = action(t, tuple(u[i] for i in p))
                w, n = action(a, v)
                if w == u:
                    for k, c in output.items():
                        U[k][j] += c * factor(n + m + EPS[k] - EPS[j])
    need(all(not (z % 2**r) for row in U for z in row), "permutation normalization")
    return [[z // 2**r for z in row] for row in U]


WORDS = [list(cwr(range(14), n)) for n in range(8)]
CODE = [[ck.encode(w) for w in v] for v in WORDS]
ID = [{u: j for j, u in enumerate(row)} for row in CODE]


@lru_cache(None)
def links(n):
    return [[ID[n + 1][m + a] for m in CODE[n]] for a in L]


def power(T, values):
    """Symmetric 7th tensor power. Values are per word, not multinomial sums."""
    old = [values]
    for n in range(7):
        adj = links(6 - n)
        result = []
        for word, key in zip(WORDS[n + 1], CODE[n + 1], strict=True):
            j = word[-1]
            prev = old[ID[n][key - L[j]]]
            new = [0] * len(CODE[6 - n])
            for k, z in enumerate(T[j]):
                if z:
                    new = [a + z * prev[q] for a, q in zip(new, adj[k], strict=True)]
            result.append(new)
        old = result
    return [r[0] for r in old]


def central_contraction(values):
    # Only five distinct products are needed; average the result over
    # simultaneous conjugation by all 24 slot permutations.
    coeff = inverse_column()
    nums = {}
    for p in PERMS:
        g = cycles(p)
        nums[g] = nums.get(g, 0) + coeff[g] / 2 ** (7 * (4 - len(g)))
    den = lcm(*(u.denominator for u in nums.values()))
    y = [0] * len(values)
    for g, u in nums.items():
        t = next(p for p in PERMS if cycles(p) == g)
        z = power(slot_permutation(t), values)
        y = [a + int(u * den) * b for a, b in zip(y, z, strict=True)]
    result = [0] * len(y)
    for p in PERMS:
        phi = [next(iter(ck.B[tuple(t[i] for i in p)].items())) for t in ck.unit]
        for i, word in enumerate(WORDS[7]):
            key = 0
            sign = 1
            for j in word:
                symbol, f = phi[j]
                key += L[symbol]
                sign *= f
            result[i] += sign * y[ID[7][key]]
    # Normalization: the distinct-column moment of a unit frame has trace one.
    need(result[0] * K**4 == 24 * den * values[0], "wrong four-column trace")
    for word, z in zip(WORDS[7], result, strict=True):
        if sum(EPS[k] for k in word) % 2:
            need(z == 0, "imaginary coefficient after class sum")
    d = gcd(*result)
    return [z // d for z in result]


def reverse(m, values):
    factors = [(-1) ** sum(bool(t[i]) for i in I if m & (1 << i)) for t in ck.unit]
    out = []
    for w, z in zip(WORDS[7], values, strict=True):
        for k in w:
            z *= factors[k]
        out.append(z)
    return out


def test(label, values):
    stats = ck.positive(dict(zip(CODE[7], values, strict=True)), kernels())
    need(stats[:2] == (153, 2856), "physical block coverage")
    print(label, "blocks, tested rows, positive pivots", *stats, flush=True)
    return stats


def load(f):
    v = ck.read(f)
    tests = ck.kl(v)
    need(tests == 2220, "incomplete equation list")
    print("normalization", v[7], "KL invariant tests", tests, flush=True)
    raw = []
    for t, k in zip(WORDS[7], CODE[7], strict=True):
        z = v.get(k, 0)
        raw.append(z * factor(sum(EPS[j] for j in t)) if z else 0)
    return v, raw


def audit(f):
    v, raw = load(f)
    tn, tm, to = local("mom"), local("mix"), local("op")
    M = power(tn, raw)
    stats = test("two contractions", M)
    need(stats == ck.positive(v), "phase-congruence rank discrepancy")
    test("one contraction, 2+0", power(tm, raw))
    B = power(tm, reverse(8, raw))
    test("one contraction, 1+1", [K * y - D * z for y, z in zip(B, M, strict=True)])
    logical = central_contraction(raw)
    for m, sig in [(0, "4+0"), (1, "3+1"), (3, "2+2")]:
        test("no contractions, " + sig, power(to, reverse(m, logical)))
    print("PASS: order-eight encoding-coordinate pseudoexpectation. Not a code.")


def negative_control(f):
    """Require the projector-only ray to fail at the predicted negative pivot."""
    _, raw = load(f)
    try:
        test("old ray, one contraction, 2+0", power(local("mix"), raw))
    except ArithmeticError as err:
        if (
            err.args != (("shape", 4, 0, 3, 0, 0, 0),)
            or not isinstance(err.__cause__, ArithmeticError)
            or err.__cause__.args != ("negative pivot",)
        ):
            raise
        print("PASS: old ray rejected at 2+0 shape (4,0,3,0,0,0), negative pivot.", flush=True)
    else:
        raise ArithmeticError("the non-liftable ray unexpectedly passed")


if __name__ == "__main__":
    certificates = HERE.parent / "certificates"
    if len(sys.argv) == 1:
        negative_control(certificates / "quartic.json.gz")
    audit(Path(sys.argv[1]) if len(sys.argv) > 1 else certificates / "logical-eight.json.gz")
