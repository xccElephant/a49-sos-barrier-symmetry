#!/usr/bin/env python3
"""Exact stdlib-only verifier for the v2.0.0 local-symmetry theorems,
single-orbit weight-mass factorization, and certificate parity checks.

Verifies:
1. Order-6 finite sieve (17 canonical signatures) -> {1122222: 1, 1222223: 266}
   post-parity profiles, plus all rational identities of the parity lemma,
   the 5-qubit rank-6 subcode contradiction (46 != 30), and the 1222223
   polynomial bounds.
2. Order-8 finite sieve (136 canonical signatures) -> {1122444: 26,
   1222344: 26, 1223444: 32} (84 post-parity profiles), forcing (3,3,3,3)
   on the rank-12 side and 1 <= d_1, d_3 <= 4 on all 26 profiles of 1222344.
3. Joint diagonal involution sieve over all 11 equivalence classes -> 0
   surviving joint profiles (cyclic C_8 diagonal subgroup).
4. Exact single-orbit weight-mass covariance W_{ij} - L(A_i)L(A_j) across
   quartic, logical-eight, factorized, and uniform certificates.
5. Byte-for-byte parity between certificates/*.json.gz and the embedded
   payloads of src/standalone.py, plus exact verification of next-cut.json.
"""
from base64 import b64decode
from fractions import Fraction as Q
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations_with_replacement as cwr, product
import json
from math import comb, factorial, gcd
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent.parent
CERTS = ROOT / "certificates"
CUBE = list(product((0, 1), repeat=7))
SIGNS = [tuple(2 * x - 1 for x in u) for u in CUBE]


def need(cond, msg="exact verification failed"):
    if not cond:
        raise ArithmeticError(msg)


def linear(a, x):
    return sum(r * s for r, s in zip(a, x))


def allowed_signatures(q):
    for a in cwr(range(q // 2 + 1), 7):
        if gcd(q, *a) != 1:
            continue
        if sum(x % 2 for x in a) < 2:
            continue
        if q == 6 and sum(x % 3 != 0 for x in a) < 6:
            continue
        canonical = min(
            tuple(sorted(min((x * t) % q, (-x * t) % q) for x in a))
            for t in range(1, q)
            if gcd(t, q) == 1
        )
        if a == canonical:
            yield a


@lru_cache(None)
def short_halfspaces():
    sets = set()
    for a in product(range(-2, 3), repeat=7):
        if not 1 <= linear(a, a) <= 11 or a < tuple(-v for v in a):
            continue
        pos = neg = 0
        for i, x in enumerate(SIGNS):
            z = linear(a, x)
            if z >= 0:
                pos |= 1 << i
            if z <= 0:
                neg |= 1 << i
        sets.update((pos, neg))
    return sorted(sets)


def initial_profiles(a, q, rank=25):
    codes = [linear(a, x) % q for x in CUBE]
    groups = [sum(1 << i for i, c in enumerate(codes) if c == s) for s in range(q)]
    hi = [g.bit_count() // (4 if 0 in a else 2) for g in groups]
    for mask in short_halfspaces():
        for s, g in enumerate(groups):
            hi[s] = min(hi[s], (g & mask).bit_count())
        if sum(hi) < rank:
            return
    links = []
    for i, x in enumerate(a):
        for s in range(q):
            room = sum(t == s and not v[i] for t, v in zip(codes, CUBE))
            links.append((s, (s + x) % q, room))

    def choose(k, z):
        j = len(z)
        if j == q:
            if k == 0:
                yield z
            return
        for t in range(max(0, k - sum(hi[j + 1 :])), min(k, hi[j]) + 1):
            y = z + (t,)
            if not any(y[r] + y[s] > v for r, s, v in links if max(r, s) <= j):
                yield from choose(k - t, y)

    yield from choose(rank, ())


def refine_profiles(a, q, profiles, max_coeff=3):
    types = sorted(set(a))
    sizes = [a.count(i) for i in types]
    bins = [[v for v, u in zip(SIGNS, CUBE) if linear(a, u) % q == j] for j in range(q)]
    max_k = [max((p[j] for p in profiles), default=0) for j in range(q)]
    groups = [
        list(cwr(range(-max_coeff, max_coeff + 1), m)) if u else [(0,) * m]
        for u, m in zip(types, sizes)
    ]
    # Pre-aggregate tightened lower quantiles per group-sum vector s
    lower = {}
    metrics = {}
    for w in product(*groups):
        coeff = sum(w, ())
        s = tuple(sum(z) for z in w)
        if s not in lower:
            lower[s] = [[-100] * (mk + 1) for mk in max_k]
            metrics[s] = sum(420 * x * x // m for x, m in zip(s, sizes))
        ls = lower[s]
        for j in range(q):
            mk = max_k[j]
            if not mk:
                continue
            vals = sorted(linear(coeff, x) for x in bins[j])
            row = ls[j]
            for k in range(1, mk + 1):
                v = vals[k - 1]
                if v > row[k]:
                    row[k] = v

    out = []
    items = list(lower.items())
    for p in profiles:
        ok = True
        for s, ls in items:
            minus = tuple(-v for v in s)
            ms = lower[minus]
            lo = -100
            hi = 100
            for j, k in enumerate(p):
                if k:
                    if ls[j][k] > lo:
                        lo = ls[j][k]
                    u = -ms[j][k]
                    if u < hi:
                        hi = u
            if lo > hi:
                ok = False
                break
            d = max(0, lo, -hi)
            if 59 * 420 * d * d > 5 * metrics[s]:
                ok = False
                break
        if ok:
            out.append(p)
    return out


def verify_order6_identities():
    # Two-site parity spin-flip eigenvalues and rank-imbalance contradiction
    for w in range(6):
        need(15 - 4 * w == -3 + 2 * (-1) ** w + (16, 16, 8, 8, 0, 0)[w])
    for r in range(14, 17):
        need(4 * r - Q(r * r, 4) <= r - 7)
    need(32 - 2 * 14 == 4 and 2 * 4 < 16 and 2 - 2 * Q(14, 16) > 0)

    # 5-qubit rank-6 subcode contradiction for 1122222
    m = [Q(1, 6), Q(2), Q(5, 6), Q(5, 6), Q(2), Q(1, 6)]
    need(sum(m) == 6 and sum(z * (5 - 2 * i) ** 2 for i, z in enumerate(m)) == 46 != 30)

    # Exact rational interpolation of all 1222223 binomial and polynomial identities
    M = [
        [sum((-1) ** j * comb(l, j) * comb(5 - l, w - j) for j in range(w + 1)) for l in range(6)]
        for w in (1, 2, 3)
    ]
    for a, b, u, v, t in product(range(3), repeat=5):
        c = 13 - a - b
        w = Q(u + v, 2)
        z = 2 * t - w
        F = (u, Q(b, 3) + v, c - t, a - u, Q(2 * b, 3) - v, t)
        G = (t, Q(2 * a, 3) - u, b - v, c - t, Q(a, 3) + u, v)
        f = [linear(row, F) for row in M]
        g = [linear(row, G) for row in M]
        need(f[0] == -g[0] == 2 * c - 13 - 3 * z + 9 * w)
        need(Q(f[1] + g[1], 2) == -2 * c + 6 * z + 18 * w)
        need(Q(f[2] - g[2], 2) == Q(52 - 10 * c, 3) - 4 * z)
        h2 = Q(6)
        for l in range(6):
            for j in range(3):
                prob = Q(comb(l, j) * comb(5 - l, 2 - j), 10)
                if (l - j + 1) % 3 == 2:
                    h2 -= F[l] * prob / 2
                if (l - j) % 3 == 2:
                    h2 -= G[l] * prob / 2
        need(h2 == Q(11, 4) - Q(7 * c, 20) + Q(3, 10) * z)

    for u, v in product(range(3), repeat=2):
        w = Q(1, 3) + u
        z = Q(1, 3) + v
        lhs7 = Q(5, 2) + (6 + 4 * z) ** 2 / 60 + Q(40, 3) * (Q(1, 5) - Q(3, 10) * z) ** 2
        need(lhs7 - Q(7, 2) == Q(4, 135) + Q(8, 45) * v + Q(22, 15) * v * v)
        lhs8 = (
            (3 - 3 * z + 9 * w) ** 2 / 10
            + (-16 + 6 * z + 18 * w) ** 2 / 40
            + (Q(28, 3) + 4 * z) ** 2 / 40
        )
        need(lhs8 - Q(11, 2) == Q(51, 220) + Q(9, 5) * u + Q(81, 5) * u * u + Q(11, 5) * (z - Q(71, 66)) ** 2)
    need(Q(5, 2) + Q(18**2, 60) > Q(15, 2))


def verify_order6():
    sigs = list(allowed_signatures(6))
    need(len(sigs) == 17, f"expected 17 order-6 signatures, got {len(sigs)}")
    data = {}
    for a in sigs:
        raw = list(initial_profiles(a, 6))
        if not raw:
            continue
        ref = refine_profiles(a, 6, raw)
        if ref:
            data["".join(map(str, a))] = ref
    need(set(data) == {"1122222", "1222223"})
    need(len(data["1122222"]) == 4 and len(data["1222223"]) == 692)
    p1 = [v for v in data["1122222"] if sum(v[::2]) in (12, 13)]
    p2 = [v for v in data["1222223"] if sum(v[::2]) in (12, 13)]
    need(p1 == [(9, 2, 2, 8, 2, 2)], f"unexpected 1122222 survivor: {p1}")
    need(len(p2) == 266, f"expected 266 1222223 survivors, got {len(p2)}")
    for v in p2:
        sides = [(v[0], v[2], v[4]), (v[3], v[5], v[1])]
        if sum(max(a, c) for a, b, c in sides) > 11:
            continue
        if sum(max(b, c) for a, b, c in sides) > 11:
            continue
        if sum(max(a, b, a + b - 2) for a, b, c in sides) > 10:
            continue
        need(sum(c for a, b, c in sides) == 11)
        need(all(2 <= a <= c and 2 <= b <= c for a, b, c in sides))
        a, b, c = next(t for t in sides if sum(t) == 13)
        need(c <= 9 and (c != 9 or a == b == 2))
    verify_order6_identities()
    print("order-6: 17 canonical signatures -> 1122222 (1), 1222223 (266); all identities exact")


def sign_classes(a):
    for b in product((0, 1), repeat=7):
        if sum(b) < 2:
            continue
        c = tuple(t ^ (u % 2) for u, t in zip(a, b))
        if sum(c) < 2:
            continue
        if any(x == 4 and t for x, t in zip(a, b)):
            continue

        def canonicalize(v):
            return tuple(t for _, t in sorted(zip(a, v)))

        if b != min(canonicalize(b), canonicalize(c)):
            continue
        yield b


def joint8_survivors(a, b, profiles):
    codes = [(linear(a, x) % 8) * 2 + (linear(b, x) % 2) for x in CUBE]
    blocks = [sum(1 << i for i, c in enumerate(codes) if c == s) for s in range(16)]
    hi = [h.bit_count() // 2 for h in blocks]
    for mask in short_halfspaces():
        hi = [min(c, (mask & h).bit_count()) for c, h in zip(hi, blocks)]
        if sum(hi) < 25:
            return
    edges = {}
    for j, (u, v) in enumerate(zip(a, b)):
        for t in range(16):
            q = 2 * ((t // 2 + u) % 8) + (v ^ (t % 2))
            place = sum(x[j] == 0 and c == t for x, c in zip(CUBE, codes))
            i, z = min(t, q), max(t, q)
            edges[i, z] = min(edges.get((i, z), 128), place)
    for k in profiles:
        if sum(k[::2]) not in (12, 13):
            continue
        options = [
            [(z, r - z) for z in range(max(0, r - hi[2 * i + 1]), min(hi[2 * i], r) + 1)]
            for i, r in enumerate(k)
        ]
        for v in product(*options):
            d = sum(v, ())
            if any(d[i] + d[j] > r for (i, j), r in edges.items()):
                continue
            if sum(b) == 2 and sum(d[1::2]) not in (12, 13):
                continue
            yield d


def verify_order8_and_joint8():
    sigs = list(allowed_signatures(8))
    need(len(sigs) == 136, f"expected 136 order-8 signatures, got {len(sigs)}")
    data = {}
    for a in sigs:
        raw = list(initial_profiles(a, 8))
        if not raw:
            continue
        ref = refine_profiles(a, 8, raw)
        if ref:
            data["".join(map(str, a))] = ref
    need(set(data) == {"1122444", "1222344", "1223444"})
    need((len(data["1122444"]), len(data["1222344"]), len(data["1223444"])) == (134, 134, 148))

    post = {
        s: [v for v in ks if sum(v[::2]) in (12, 13)]
        for s, ks in data.items()
    }
    need((len(post["1122444"]), len(post["1222344"]), len(post["1223444"])) == (26, 26, 32))

    # Every post-parity profile forces (3,3,3,3) on the rank-12 side
    for s, ks in post.items():
        first = 1 if s == "1223444" else 0
        for v in ks:
            need(all(v[j] == 3 for j in range(first, 8, 2)), f"broken (3,3,3,3) on {s}: {v}")
        # On 1222344, verify the explicit minor bound 1 <= d_1, d_3 <= 4 and d_1 + d_3 >= 5
        # for the two odd effective order-4 charges (v[3], v[7]) on the rank-13 side
        # (mod-8 odd charges 1,3,5,7 map to effective order-4 charges t=(c-1)/2 = 0,1,2,3).
        if s == "1222344":
            for v in ks:
                d1, d3 = v[3], v[7]
                need(1 <= d1 <= 4 and 1 <= d3 <= 4, f"1222344 minor bound failed: {v}")
                need(d1 + d3 >= 5, f"1222344 odd-charge sum>=5 failed: {v}")

    # Joint diagonal involution sieve over all 11 equivalence classes
    class_count = 0
    for s, ks in data.items():
        a = tuple(map(int, s))
        for b in sign_classes(a):
            class_count += 1
            sols = list(joint8_survivors(a, b, ks))
            need(len(sols) == 0, f"unexpected joint8 survivor for {s} {b}: {sols[:1]}")
    need(class_count == 11, f"expected 11 joint8 classes, got {class_count}")
    print("order-8: 136 canonical signatures -> 26+26+32=84 post-parity; 11 joint8 classes -> 0 survivors")


def verify_single_orbit_variances():
    expected = {
        "quartic.json.gz": (Q(0), Q(119909913323070591, 1600000000000000000000), False),
        "logical-eight.json.gz": (Q(0), Q(7991580783813565071, 160000000000000000000000), False),
        "factorized.json.gz": (Q(0), Q(0), True),
        "uniform.json.gz": (Q(1, 1000), Q(0), True),
    }
    for fname, (exp_a1, exp_var2, exp_rank1) in expected.items():
        d = json.loads(gzip.decompress((CERTS / fname).read_bytes()))
        m = d["moments"]
        N = m["0000000"]

        def get_word(c0, c1, c6, cb):
            w1 = "0" * c0 + "1" * c1 + "6" * c6 + "b" * cb
            w2 = "0" * c0 + "1" * c6 + "6" * c1 + "b" * cb
            if w1 in m:
                return Q(m[w1], N)
            if w2 in m:
                return Q(m[w2], N)
            return Q(0)

        mu = [Q(comb(7, i)) * get_word(7 - i, i, 0, 0) for i in range(8)]
        need(mu[0] == 1 and mu[1] == exp_a1 and sum(mu) == Q(128, 25), f"bad weight means in {fname}")
        W = [[Q(0)] * 8 for _ in range(8)]
        for i in range(8):
            for j in range(8):
                s = Q(0)
                for k in range(max(0, i + j - 7), min(i, j) + 1):
                    mult = factorial(7) // (
                        factorial(k) * factorial(i - k) * factorial(j - k) * factorial(7 - i - j + k)
                    )
                    s += mult * get_word(7 - i - j + k, i - k, j - k, k)
                W[i][j] = s
        var2 = W[2][2] - mu[2] * mu[2]
        need(var2 == exp_var2, f"{fname}: Var(A2)={var2} != {exp_var2}")
        max_err = max(abs(W[i][j] - mu[i] * mu[j]) for i in range(8) for j in range(8))
        need((max_err == 0) == exp_rank1, f"{fname}: rank-1 mismatch max_err={max_err}")
    print("single-orbit W_ij: exact A2 variances and rank-1 factorization verified on all 4 tensors")


def verify_certificate_parity_and_next_cut():
    # Confirm sidecar certificates match embedded standalone.py payloads byte-for-byte
    text = (ROOT / "src" / "standalone.py").read_text(encoding="utf-8")
    idx0 = text.index("BLOBS={")
    idx1 = text.index("\ndef payload(")
    ns = {}
    exec(text[idx0:idx1], ns)
    blobs = ns["BLOBS"]

    sidecars = [
        "pure-rains.json.gz",
        "pure-central.json.gz",
        "pure-lo.json.gz",
        "pure-hi.json.gz",
        "biased-rains.json.gz",
        "biased-cuts.json.gz",
        "biased-lo.json.gz",
        "biased-hi.json.gz",
    ]
    for name in sidecars:
        disk_bytes = (CERTS / name).read_bytes()
        emb_bytes = b64decode(blobs[name])
        need(disk_bytes == emb_bytes, f"embedded/sidecar byte mismatch for {name}")

    # Also verify anchors inside standalone.py match factorized, uniform, general-26
    anchors = json.loads(gzip.decompress(b64decode(blobs["anchors.json.gz"])))
    for akey, fname in [("pure", "factorized.json.gz"), ("bias", "uniform.json.gz"), ("dual", "general-26.json.gz")]:
        disk_bytes = (CERTS / fname).read_bytes()
        emb_bytes = b64decode(anchors[akey]["payload"])
        need(disk_bytes == emb_bytes, f"anchor[{akey}]/sidecar mismatch for {fname}")

    # Verify next-cut.json active 3-coordinate evaluation on sidecar certificates
    cut = json.loads((CERTS / "next-cut.json").read_text(encoding="utf-8"))
    nv = json.loads((CERTS / "next-values.json").read_text(encoding="utf-8"))
    coeffs = {k: Q(v) for k, v in cut["linear"]["impure-omitted-norm"].items()}
    need(coeffs == {"AAbPb": 4, "AAbPab": 4, "AABaaB": 1})

    for stem, fname, sign_expect in [
        ("biased-rains", "biased-rains.json.gz", 1),
        ("biased-cuts", "biased-cuts.json.gz", -1),
        ("biased-lo", "biased-lo.json.gz", -1),
        ("biased-hi", "biased-hi.json.gz", -1),
    ]:
        d = json.loads(gzip.decompress((CERTS / fname).read_bytes()))
        den = int(d["den"])
        vals = d["values"]
        g00 = Q(vals["AAbPb"], den)
        g01 = Q(vals["AAbPab"], den)
        g11 = Q(vals["AABaaB"], den)
        stress = 4 * g00 + 4 * g01 + g11
        det = g00 * g11 - g01 * g01
        need(stress == Q(nv[stem]["stress"]), f"next-cut stress mismatch on {stem}")
        need(det == Q(nv[stem]["determinant"]), f"next-cut det mismatch on {stem}")
        need((stress > 0) if sign_expect > 0 else (stress < 0), f"unexpected sign on {stem}: {stress}")

    # Pure center: P R_b = 0 kills AAbPb and AAbPab, and pure idempotence R_i^2 = R_i, S_i^2 = S_i
    # reduces AABaaB to ABaB ~ ABAb (site relabeling a<->b and cyclic shift).
    dp = json.loads(gzip.decompress((CERTS / "pure-central.json.gz").read_bytes()))
    p_stress = Q(dp["values"]["ABAb"], int(dp["den"]))
    need(p_stress == Q(171558384813455321056519, 9019431321600000000000000) and p_stress > 0)
    print("certificate parity & next-cut: 11 embedded payloads match disk; 3-coordinate cut exact")


if __name__ == "__main__":
    verify_order6()
    verify_order8_and_joint8()
    verify_single_orbit_variances()
    verify_certificate_parity_and_next_cut()
    print("PASS: all v2.0.0 symmetry, variance, and parity checks succeeded.")
