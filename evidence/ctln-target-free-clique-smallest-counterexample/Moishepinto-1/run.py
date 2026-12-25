"""Exact CTLN audit, including the first two levels of instability. See README.md."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import json
from math import comb, factorial


def require(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def exact(a, b):
    q, r = divmod(a, b)
    require(r == 0, ("nonexact division", a, b))
    return q


def det(matrix):
    """Fraction-free elimination. Arbitrary precision integers only."""
    a = [list(row) for row in matrix]
    d = sign = 1
    for i in range(len(a) - 1):
        if not a[i][i]:
            j = next((h for h in range(i + 1, len(a)) if a[h][i]), None)
            if j is None:
                return 0
            a[i], a[j] = a[j], a[i]
            sign = -sign
        pivot = a[i][i]
        for row in a[i+1:]:
            for k in range(i + 1, len(a)):
                row[k] = exact(pivot*row[k] - row[i]*a[i][k], d)
        d = pivot
    return sign * a[-1][-1]


def replace(a, j):
    return [[1 if k == j else v for k, v in enumerate(row)] for row in a]


def principal(a):
    for mask in range(1, 1 << len(a)):
        sub = [i for i in range(len(a)) if mask >> i & 1]
        yield [[a[i][j] for j in sub] for i in sub]


def characteristic(a):
    """Descending coefficients of det(z I + a), summed by principal minors."""
    p = [1] + [0]*len(a)
    for block in principal(a):
        p[len(block)] += det(block)
    return p


def hurwitz(p, k):
    return det([[p[h] if 0 <= (h := 2*j+1-i) < len(p) else 0
                 for j in range(k)] for i in range(k)])


def interpolate(values):
    """f(0),...,f(d) -> integer coefficients of f, LOW degree first."""
    d = len(values) - 1
    out = [0]*(d+1)
    scale = factorial(d)
    base = [scale]
    for k in range(d+1):
        for j, x in enumerate(base):
            out[j] += values[0]*x
        if k < d:
            values = [y-x for x, y in zip(values, values[1:])]
            # base = d! binom(X,k). Next multiply by (X-k)/(k+1).
            base = [exact(x-k*y, k+1) for x, y in zip([0]+base, base+[0])]
    return [exact(x, scale) for x in out]


def sign(p):
    """A nonzero sign certifies strict sign on the entire positive half-line."""
    if min(p) >= 0 and max(p) > 0:
        return 1
    if max(p) <= 0 and min(p) < 0:
        return -1
    return 0


def orbits(n):
    """Mark every relabeling of the first unmarked labeled graph."""
    indices = range(n)
    rows = [[r for r in range(1 << n) if not r >> i & 1] for i in indices]
    relabel = []
    for t in permutations(indices):
        table = [sum(((r >> t[i]) & 1) << i for i in indices) for r in range(1 << n)]
        relabel.append((t, table))
    seen = set()
    for g in product(*rows):
        if g not in seen:
            before = len(seen)
            seen.update(tuple(table[g[i]] for i in t) for t, table in relabel)
            yield g, len(seen)-before
    require(len(seen) == 1 << (n*(n-1)), ("coverage", n))


def matrix(g, a, d, b=0):
    """a I + d N + b J. A row bit j denotes a missing input from j."""
    return [[a*(i == j) + d*((r >> j) & 1) + b for j in range(len(g))]
            for i, r in enumerate(g)]


def pencil(g, a, d):
    # det(zI+aI+dN+bJ) is affine in b since J has rank one.
    return [characteristic(matrix(g, a, d, b)) for b in (0, 1)]


def minor_sign(pair, k):
    p, q = pair
    return sign(interpolate([hurwitz([x+b*(y-x) for x, y in zip(p, q)], k)
                             for b in range(k+1)]))


def feasible_polynomials(g):
    # Columns of the samples are det(I+tN), followed by all Cramer numerators.
    n = len(g)
    samples = []
    for w in range(n+1):
        m = matrix(g, 1, 2+w)
        samples.append([det(m)] + [det(replace(m, i)) for i in range(n)])
    return [interpolate(col) for col in zip(*samples)]


def divide(p, factor):
    """Exact division by a monic factor in descending order, or None."""
    if len(p) < len(factor):
        return None
    r = list(p)
    k = len(p) - len(factor) + 1
    for i in range(k):
        for j in range(1, len(factor)):
            r[i+j] -= r[i]*factor[j]
    return None if any(r[k:]) else r[:k]


def times(a, b):
    p = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            p[i+j] += x*y
    return p


# The five residual cases. Each entry specifies the row masks and the exact
# polynomial F(z,s) = det(zI + I + 2N + (s-1)J) from the proof.
A = (2, 12, 9, 21, 6)
B = (2, 28, 9, 18, 6)
C = (6, 9, 18, 21, 3)
D = (2, 4, 9, 2, 2)
E = (6, 12, 19, 5, 11)


def cubic(label, s):
    return {
        "B": [1, 5*s, -1, 3*s],
        "C": [1, 5*s, 5-2*s, 21*s+2],
        "D": [1, 5*s-2, 5-2*s, 21*s-4],
        "E": [1, 5*s, 3-4*s, 15*s+4]
    }[label]


def special(label, s):
    if label == "A":
        return [1, 5*s, 6, 30*s, 9, 13*s]
    factor = [1, 2, 1] if label == "D" else [1, 0, 3]
    return times(factor, cubic(label, s))


def classify(g):
    if not any(g):
        return "clique"
    n = len(g)
    m = matrix(g, 1, 2)
    if any(i != j and all(x >= y for x, y in zip(u, v))
           for i, u in enumerate(m) for j, v in enumerate(m)):
        return "dominance"
    pair = pencil(g, 3, 5)
    if any(sign([x, y-x]) < 0 for x, y in zip(*pair)):
        return "coefficient"
    if any(minor_sign(pair, k) < 0 for k in range(2, n)):
        return "Hurwitz"
    cr = feasible_polynomials(g)
    signs = list(map(sign, cr))
    if 1 in signs[1:] and -1 in signs[1:]:
        return "infeasible"
    p = pencil(g, 1, 2)
    for name, masks in zip("ABCDE", (A, B, C, D, E)):
        if g == masks:
            require(p == [special(name, s) for s in (1, 2)], ("factor", g))
            if g in (A, B):
                j = 3 if g == A else 5
                require(cr[j] == [1, -2, -3, -1, 0, 0], ("transition", g))
                signs.pop(j)
            require(min(signs) == 1, ("Cramer", g))
            return name
    # Equality requires a pure imaginary factor. Certify every residual root
    # has negative real part for every b=s-1>0, allowing repeated factors.
    require(min(signs) == 1, ("Cramer", g))
    for f in ([1, 0, 3], [1, 0, 10, 0, 5]):
        while True:
            quotient = [divide(v, f) for v in p]
            if None in quotient:
                break
            p = quotient
    require(len(p[0]) <= n-1, ("missing imaginary factor", g))
    require(all(minor_sign(p, k) == 1 for k in range(1, len(p[0]))),
            ("residual stability", g))
    return "equality"


def shift(p, numerator, scale):
    """Return scale^n p((z+numerator)/scale), with n = degree(p)."""
    n = len(p)-1
    return [sum(p[i]*scale**i*comb(n-i, j-i)*numerator**(j-i)
                for i in range(j+1)) for j in range(n+1)]


def check_order():
    # A has some root strictly to the right of zero. Its rightmost real
    # part is less than 7/(50s). B has a root strictly beyond this line.
    require(minor_sign([special("A", s) for s in (1, 2)], 3) == -1, "A > 0")
    for name, orders, want in [("A", range(1, 6), 1), ("B", [2], -1)]:
        for k in orders:
            # Entry index j contributes degree at most j+1 in s.
            degree = k*(k+1)//2 + k
            vals = []
            for s in range(1, degree+2):
                p = special("A", s) if name == "A" else cubic("B", s)
                vals.append(hurwitz(shift(p, 7, 50*s), k))
            require(sign(interpolate(vals)) == want, ("separator", name, k))
    # Feasibility of A or B forces s > 3. Check the upper bound for B.
    for k in (1, 2, 3):
        vals = [hurwitz(shift(cubic("B", s), 1, 10), k) for s in range(3, k+4)]
        require(sign(interpolate(vals)) == 1, ("B upper", k))
    # The C and D cubics cross their Hurwitz boundaries as in the proof.
    for label, den, want in [("C", 10, -1), ("C", 5, 1), ("D", 10, -1),
                              ("E", 5, -1)]:
        vals = [hurwitz(shift(cubic(label, s), 1, den), 2) for s in (1, 2, 3)]
        require(sign(interpolate(vals)) == want, ("cubic", label, den))
    for s in (1, 2, 3):
        # At shift 1/5 the scaled H2 for D is exactly 100s-372.
        require(hurwitz(shift(cubic("D", s), 1, 5), 2) == 100*s-372, "D threshold")

    # At standard weights s=3. The second distinct abscissa is (1+3u)/8.
    for y, want in [(189004833794, -1), (189004833795, 1)]:
        u = (8*Fraction(y, 10**12)-1)/3
        value = u**3 + 15*u**2 + 56*u - 10
        require(want*value > 0, "standard second level")


def witness(g, scale, eps, delta):
    """Check the full fixed point at epsilon=eps/scale, delta=delta/scale."""
    n = len(g)
    require(0 < eps < scale and delta > 0 and eps*(scale+delta) < delta*scale,
            "illegal parameters")
    require(any(g) and all(0 <= r < 1 << n and not (r >> i & 1)
                           for i, r in enumerate(g)), "invalid graph or clique")
    m = matrix(g, eps, eps+delta, scale-eps)
    den = det(m)
    require(den > 0, "determinant")
    x = [Fraction(scale*det(replace(m, i)), den) for i in range(n)]
    require(min(x) > 0, "inactive coordinate")
    for row in m:
        require(sum(a*v for a, v in zip(row, x)) == scale, "fixed point")
    p = characteristic(m)
    minors = [hurwitz(p, k) for k in range(1, n+1)]
    require(min(minors) > 0, "not strictly Hurwitz")
    count = 0
    for block in principal(m):
        require(det(block) != 0, "singular principal block")
        for j in range(len(block)):
            require(det(replace(block, j)) != 0, "zero Cramer numerator")
        count += 1
    require(count == (1 << n)-1, "subset coverage")
    print("size", n, "scale", scale, "x", [str(v) for v in x])
    print("det(zI + scaled matrix)", p, "Hurwitz minors", minors)
    return n


def main():
    check_order()
    for n, expected, equal, labeled in [(2, 3, 0, 0), (3, 16, 1, 2),
                                        (4, 218, 2, 32), (5, 9608, 13, 1164)]:
        counts, totals = Counter(), Counter()
        for g, size in orbits(n):
            tag = classify(g)
            counts[tag] += 1
            totals[tag] += size
            if tag == "equality":
                print("attains equality", g, "orbit", size)
        require(sum(counts.values()) == expected and counts["clique"] == 1, "orbits")
        require(sum(totals.values()) == 1 << (n*(n-1)), "label count")
        require((counts["equality"], totals["equality"]) == (equal, labeled), "equality")
        require(all(counts[c] == int(n == 5) for c in "ABCDE"), "exceptions")
        print("size", n, "classes", dict(counts), "labeled", dict(totals))
    lower = n + 1
    upper = witness((48, 32, 32, 19, 12, 24), 2500, 25, 29)  # Geneson, #5
    witness((160, 24, 290, 128, 320, 130, 10, 272, 10), 4, 1, 2)  # #54
    require(lower <= upper, "inconsistent bounds")
    print(json.dumps({"interval": [str(lower), str(upper)]}))


if __name__ == "__main__":
    main()
