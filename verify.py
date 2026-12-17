"""Independent finite checks for the nonexistence of CW(182,144).

Run with Python 3.10+ and no packages. The proof in the paper does not
rely on this enumeration. All calculations here use integers.
"""

from collections import Counter
from itertools import product
from math import gcd

N = 91
G = tuple(x for x in range(N) if gcd(x, N) == 1)
H = tuple(2**j % N for j in range(12))
J = tuple(3**j % N for j in range(6))


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def cyclic(a, b):
    """Multiply in Z[C_n]."""
    n = len(a)
    out = [0] * n
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[(i + j) % n] += x * y
    return tuple(out)


def energy(a):
    return cyclic(a, tuple(a[-i] for i in range(len(a))))


def flat(a, weight):
    return energy(a) == (weight,) + (0,) * (len(a) - 1)


def primitive(a):
    """Coefficients in the basis zeta^t for t a unit modulo 91."""
    return tuple(a[t] - a[78 * t % N] - a[14 * t % N] + a[0] for t in G)


def period_vector(x, p, q):
    out = [0] * N
    for i, v in enumerate(x):
        for j in range(72 // len(x)):
            out[(q**i * p**j) % N] = v
    return tuple(out)


def signed_rotations(x):
    for i in range(len(x)):
        y = x[i:] + x[:i]
        yield y
        yield tuple(-v for v in y)


def shells(p, q, g, h):
    """Generate all trace candidates before testing the full relative norm.

    The three positions j, j+g, j+2g form a group. At most one entry
    differs by 1 from its group's common value. Since sum(T_j^2) <= 324,
    every common value has absolute value at most 6.
    """
    prime = 3 * g + 1
    n = 3 * g
    target = 3 * n * h
    solutions = set()
    for base in product(range(-6, 7), repeat=g):
        sums = [3 * a for a in base]
        total = sum(sums)
        square = sum(t * t for t in sums)
        if prime * square - 3 * total**2 == target:
            solutions.add(base * 3)
        for k in range(g):
            for sign in (-1, 1):
                Q = square + 2 * sign * sums[k] + 1
                if 182 + prime * Q - 3 * (total + sign) ** 2 != target:
                    continue
                for pos in range(k, n, g):
                    x = list(base * 3)
                    x[pos] += sign
                    solutions.add(tuple(x))
    valid = set()
    for x in solutions:
        a = period_vector(x, p, q)
        t = energy(a)
        # Tr(zeta^i) is the product of the two prime Ramanujan sums.
        trace = sum(
            z * (6 if i % 7 == 0 else -1) * (12 if i % 13 == 0 else -1)
            for i, z in enumerate(t)
        )
        require(trace == 72 * h, "trace mismatch")
        if primitive(t) == (h,) * 72:
            valid.add(x)
    reps = sorted({min(signed_rotations(x)) for x in valid})
    require({y for x in reps for y in signed_rotations(x)} == valid, "orbit mismatch")
    print(
        f"Fixed by {p}: trace shell {len(solutions)}, norm {h}: {len(valid)}, representatives {len(reps)}"
    )
    expected = (22, 22, 4) if p == 2 else (194, 42, 4)
    require((len(solutions), len(valid), len(reps)) == expected, "period counts")
    return [period_vector(x, p, q) for x in reps]


def projection(w, p, divisor):
    """Determine the p row sums by congruences modulo the other prime."""
    mod = N // p
    sums = []
    for i in range(p):
        possible = [
            t
            for t in range(-12, 13, divisor)
            if (p * (t - sum(w[i::p])) + sum(w) - 12) % mod == 0
        ]
        if len(possible) != 1:
            return None
        sums.append(possible[0])
    if sum(sums) != 12 or not flat(sums, 144):
        return None
    return sums


def recover(w):
    rows = projection(w, 7, 3)
    cols = projection(w, 13, 4)
    if rows is None or cols is None:
        return None
    r = [rows[i] - sum(w[i::7]) for i in range(7)]
    c = [cols[j] - sum(w[j::13]) for j in range(13)]
    t = sum(w) - 12
    a = []
    for k, b in enumerate(w):
        s = 7 * r[k % 7] + 13 * c[k % 13] + t
        require(s % N == 0, "nonintegral lift")
        a.append(b + s // N)
    require(
        sum(a) == 12 and flat(a, 144) and primitive(a) == primitive(w), "invalid lift"
    )
    return tuple(a)


def exception():
    """The one exceptional product, for all three choices of missing coset."""

    def row(i):
        return 0 if i == 0 else 2 if i in (1, 2, 4) else 1

    for m in (1, 2, 3):
        missing = {2**m * 3**j % 13 for j in range(3)}

        def col(j, excluded=missing):
            return int(j != 0 and j not in excluded)

        U = [int(k in H) - int(k % 13 == 0) * row(k % 7) for k in range(N)]
        V = [int(k % 7 == 0) * col(k % 13) - int(k in J) for k in range(N)]
        w = cyclic(U, V)
        T = w[27], sum(w[6::7]), sum(w[1::13]), sum(w)
        require(T == (-2, -13, 13, 9), "exceptional convolution")
        require(
            w[27] + (7 * (6 + 13) + 13 * (-4 - 13) + 9 - 12) // 91 == -3,
            "exceptional entry",
        )
    print("All three exceptional products force A[27] = -3.")


def patterns():
    us = shells(2, 3, 2, 16)
    vs = shells(3, 2, 4, 9)
    found = []
    lifts = Counter()
    for u, v, sign in product(us, vs, (1, -1)):
        w = tuple(sign * x for x in cyclic(u, v))
        a = recover(w)
        if a is None:
            lifts["projection"] += 1
            continue
        if max(map(abs, a)) > 2:
            lifts["amplitude"] += 1
            continue
        r = [sum(a[i::7]) // 3 for i in range(7)]
        c = [sum(a[j::13]) // 4 for j in range(13)]
        require(all(x == r[k % 7] * c[k % 13] for k, x in enumerate(a)), "product form")
        require(flat(r, 16) and flat(c, 9), "factor autocorrelations")
        require(sorted(map(abs, c)) == [0] * 4 + [1] * 9, "column support")
        require(
            sorted(map(abs, r)) in ([0] * 3 + [2] * 4, [1] * 4 + [2] * 3), "row support"
        )
        lifts["valid"] += 1
        found.append(a)
    require(lifts == Counter(projection=22, amplitude=6, valid=4), "lift counts")
    print(
        "32 signed products. Excluded by projection: 22. Excluded by amplitude: 6. Valid: 4."
    )
    return found


def support(a, value):
    return sum(1 << j for j, v in enumerate(a) if abs(v) == value)


def crosscheck(classes):
    """All relative shifts and unit multipliers, including the identity."""
    orbits = [
        {tuple(a[(i * k + s) % N] for i in range(N)) for k in G for s in range(N)}
        for a in classes
    ]
    require(all(len(s) == 728 for s in orbits), "orbit size")
    require(len(set.union(*orbits)) == 2912, "orbit overlap")
    counts = Counter()
    for a, b, k in product(classes, classes, G):
        odd = support(a, 1)
        double = support(a, 2)
        for shift in range(N):
            t = tuple(b[(i * k + shift) % N] for i in range(N))
            if odd != support(t, 1):
                counts["parity"] += 1
            else:
                counts[(double & support(t, 2)).bit_count()] += 1
    require(
        sum(counts.values()) == 104832 and min(j for j in counts if j != "parity") == 5,
        "compatibility",
    )
    require(counts[0] == 0, "compatible pair!")
    print("Four disjoint affine orbits of size 728. Total with sum +12: 2912.")
    print("104832 relative alignments. Compatible pairs: 0.")


def main():
    require({i * j % N for i in H for j in J} == set(G), "Galois group")
    require(set(H) & {(27 - j) % N for j in J} == {37, 57}, "orbit intersection")
    exception()
    crosscheck(patterns())
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
