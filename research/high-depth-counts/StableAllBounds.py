"""All-genus certificate for the weighted Kunz words in Question 8.1.

Each letter (k,r) has weight z**k and level max(k,r+1).
The program upper-bounds all words of maximum level at least 4, even
without the condition on the first two positive members of the ideal.
The bounds include all lengths and all weights by cyclic convolution.

Run with Python 3, without -O. Only the standard library is used.
"""

from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions are part of this certificate.")

Z = F(366026, 10**6)
MOD = 128
LAYERS = 120
BITS = 50
UNIT = 1 << BITS
BASE = 1 << 128
RING = BASE**MOD - 1
ONES = RING // (BASE - 1)
LOW = ONES * (UNIT - 1)
HIGH = RING ^ LOW


class Series:
    """Upper bounds in the cyclic ring, scaled by UNIT and packed in BASE.

    The sum of the 128 digits stays below 2**63. A cyclic product thus
    has digit sum below 2**126 before rounding. No carries between digits
    are possible, including when adding UNIT-1 to each digit. Reduction
    modulo BASE**MOD-1 folds powers exactly, and reduction modulo BASE-1
    returns the true digit sum under this invariant.
    """

    __slots__ = ("n", "mass")

    def __init__(self, n):
        assert 0 <= n < RING
        self.n = n
        self.mass = n % (BASE - 1)
        assert self.mass < 2**63

    def __add__(self, other):
        return Series(self.n + other.n)

    def __rmul__(self, factor):
        assert isinstance(factor, int) and 0 <= factor <= 100
        return Series(factor * self.n)

    def __mul__(self, other):
        raw = self.n * other.n % RING
        return Series(((raw + LOW) & HIGH) >> BITS)

    def minus_one(self):
        assert self.n % BASE >= UNIT
        return Series(self.n - UNIT)


ZERO = Series(0)
ONE = Series(UNIT)
Z1 = Series(((Z.numerator * UNIT + Z.denominator - 1) // Z.denominator) * BASE)
W = [ONE]
for exponent in range(20):
    W.append(W[-1] * Z1)


def star(x):
    """Geometric series by doubling with a certified positive remainder."""
    assert x.mass < UNIT
    s = ONE
    while x.mass * 10000 > UNIT:
        s = s + s * x
        y = x * x
        assert y.mass < x.mass
        x = y
    # s*(1+x+x^2) omits at most ||s|| * 10^-12 / (1-10^-4)
    # in total. Add an upper bound on that amount to every residue.
    tail = (2 * s.mass + 10**12 - 1) // 10**12
    return s + s * x + s * (x * x) + Series(tail * ONES)


def alphabet(d):
    return [(k, r) for k in range(1, d + 1) for r in range(min(k, d-1) + 1)]


def compatible(left, right, d, kind):
    k, r = left
    j, s = right
    if kind == "K":
        return k + j >= d
    return min(k + s, j + r) >= d - 1


def reflection(d, kind):
    # One mirrored pair, and one possible fixed letter.
    letters = alphabet(d)
    pair = sum((W[a[0]+b[0]] for a in letters for b in letters
                if compatible(a, b, d, kind)), ZERO)
    middle = sum((W[a[0]] for a in letters if compatible(a, a, d, kind)), ZERO)
    return pair, middle


def segment(d, kind):
    pair, middle = reflection(d, kind)
    return (ONE + middle) * star(pair)


# The first p-1 letters are reflected at the level-4 K pivot.
# Mark p by t. In the algebra t^3=AA*t the functional
# [1,t,t^2] -> [0,1,BB] evaluates t^p to the first segment's weight.
AA, BB = reflection(4, "K")


def add(f, g):
    return tuple(x+y for x, y in zip(f, g))


def product(f, g):
    f0, f1, f2 = f
    g0, g1, g2 = g
    return (f0*g0,
            f0*g1 + f1*g0 + AA*(f1*g2 + f2*g1),
            f0*g2 + f1*g1 + f2*g0 + AA*(f2*g2))


def star_t(x):
    t = star(AA*(x*x))
    return ONE, x*t, (x*x)*t


def star_t2(x):
    return ONE, ZERO, x*star(AA*x)


def project(f):
    return (4*W[4]) * (f[1] + BB*f[2])


X = alphabet(3)
L = alphabet(2)


def endpoints(letters):
    return [W[k] if (k,r) in letters else ZERO for k,r in X]


def diagonal(kind):
    return [W[a[0]] if compatible(a, a, 3, kind) else ZERO for a in X]


def extend(values, kind):
    return [W[a[0]] * sum((v for v, b in zip(values, X)
                            if compatible(a,b,3,kind)), ZERO) for a in X]


def select(values, letters):
    return sum((v for v, a in zip(values, X) if a in letters), ZERO)


def blocks(long_path, low_path, fixed, pivot):
    """Endpoint words L*, X*, L* pivot X* for one reflected block.

    Each pair of endpoints counts an alternating path of length 2k
    in vertices. A fixed endpoint counts k vertices with a loop test.
    The two ends may have different alphabet restrictions. Strip an
    L-X pair repeatedly until the pivot is central or is paired once.
    """
    ll = select(low_path, L)
    lx = select(long_path, L)
    xx = select(long_path, X)
    lp = select(low_path, pivot)
    xp = select(long_path, pivot)
    low = (ONE + select(fixed, L))*star(ll)
    any_word = product((ONE, select(fixed, X), ZERO), star_t2(xx))
    center = (select(fixed, pivot) + lp*low, ZERO, ZERO)
    center = add(center, product((ZERO, xp, ZERO), any_word))
    marked = product(center, star_t(lx))
    return low, any_word, marked


def two_reflections(kind):
    """Secondary pivot in the right segment, of type K or R at level 3."""
    pivot = [a for a in X if a not in L and (a[0] == 3) == (kind == "K")]
    primary = "K"
    x = extend(endpoints(X), primary)
    low = extend(endpoints(L), primary)
    odd_fixed = diagonal(primary)
    even_fixed = extend(diagonal(kind), primary)
    _, any_word, marked = blocks(x, low, odd_fixed, pivot)

    # If the secondary pivot is at l <= p+1, the second reflection
    # has empty domain. The extra powers t^(p-l+1) supply the slack.
    result = project(product(marked, star_t(ONE)))

    for k in range(1, LAYERS):
        # Two additional vertices in each ordinary path. In a self-paired
        # path we add two vertices only when its parity agrees.
        x = extend(extend(x, kind), primary)
        low = extend(extend(low, kind), primary)
        if k % 2:
            fixed = even_fixed
            even_fixed = extend(extend(even_fixed, kind), primary)
        else:
            odd_fixed = extend(extend(odd_fixed, kind), primary)
            fixed = odd_fixed
        u, new_any, new_marked = blocks(x, low, fixed, pivot)
        # r=k*d+s, 0<=s<d. The first s endpoints use k+1 layers,
        # the remaining d-s use k. Split before or after the pivot.
        before = product((u, ZERO, ZERO), marked)
        nonempty = (any_word[0].minus_one(), any_word[1], any_word[2])
        after = product(new_marked, nonempty)
        result = result + project(add(before, after))
        any_word, marked = new_any, new_marked
    return result


def finite_part():
    # Level 4, type K with all right letters in L. A mirrored pair
    # forbids (1,1), so its polynomial is 8*z^3+4*z^4.
    small_right = (ONE + 2*W[2])*star(8*W[3]+4*W[4])
    result = (4*W[4]) * (segment(4, "K")*small_right)
    for d in range(4, 11):
        for kind in ("K", "R"):
            if d == 4 and kind == "K":
                continue
            pivot = d*W[d] if kind == "K" else W[d-1]
            result = result + pivot*(segment(d, kind)*segment(d-1, kind))
    return result + two_reflections("K") + two_reflections("R")


def large_level_tail():
    # For d>=10 both pair rules imply k+j>=9. At k+j=n the
    # unrestricted count is (n-1)(n+1)(n+6)/6. The ratio for
    # successive n decreases and is <=1/2 after weighting.
    assert Z * F(9*11*16, 8*10*15) < F(1,2)
    pair = 2*F(8*10*15,6)*Z**9
    middle = Z*(2-Z)/(1-Z)**2
    assert pair < 1 and (1+middle)/(1-pair) < 3
    # Sum 9*(q*z^q+z^(q-1)) for q>=11.
    return 9*(Z**11*(11/(1-Z)+Z/(1-Z)**2)+Z**10/(1-Z))


def long_path_tail():
    # The primary matrix acts on letters in X. In the orthonormal
    # basis of the two weight vectors for k=1 and k>=2 its matrix
    # is [[0,sqrt(u*v)],[sqrt(u*v),v]]. The secondary R matrix
    # uses its Frobenius norm. Both are symmetric.
    u, v = 2*Z, 3*Z**2+3*Z**3
    total = F(13,10)
    assert u+v < total
    a, b = F(966,1000), F(986,1000)
    assert a*a > v*a+u*v
    assert sum(Z**(i[0]+j[0]) for i in X for j in X
               if compatible(i,j,3,"R")) < b*b
    rho = F(954,1000)
    assert a < b and a*b < rho
    # Prefix of p-1 letters has weight at most 1 for each p.
    assert AA.mass < UNIT and BB.mass < UNIT
    # Each endpoint costs at most M_k=1.3*rho^floor((k-1)/2).
    # For fixed d>=2, p has d-1 choices and s has d choices.
    # Sum d*(d-1)*M_k^d, then bound its denominator uniformly.
    M = total*rho**((LAYERS-1)//2)
    assert M < 1
    return 2*4*Z**4 * 2/(1-M)**3 * (2*M**2/(1-rho**2))


def main():
    data = finite_part()
    digits = [(data.n >> (128*i)) % BASE for i in range(MOD)]
    assert sum(digits) == data.mass
    peak = max(digits)
    print("largest folded numerator", peak, "denominator", UNIT,
          "residue", digits.index(peak))
    high = large_level_tail()
    long = long_path_tail()
    assert F(peak, UNIT) < F(68,100)
    assert high < F(1,100)
    assert long < F(10,100)
    assert F(peak, UNIT)+high+long < F(79,100)
    print("finite < 0.68, high-level tail < 0.01, long-path tail < 0.10")
    # z0 is the positive root of 2*z+2*z^2=1.
    lower = F(366,1000)
    assert 2*lower+2*lower**2 < 1 < 2*Z+2*Z**2
    assert 22*lower**3 > 1 and 58*lower**4 > 1
    print("bad source bound < 0.79, low-level surplus > 1 for h >= 3")


if __name__ == "__main__":
    main()
