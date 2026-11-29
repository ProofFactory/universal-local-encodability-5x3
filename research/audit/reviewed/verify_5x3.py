"""Verify the orthonormal orbit and its commuting projections with exact integer pairs.

A pair (a,b) represents a+b*phi, phi^2=phi+1. Matrices store twice each
rotation entry. Classes and products are checked on the enumerated group.
Run with Python 3, using only the standard library.
"""
if not __debug__:
    raise SystemExit("Run without -O so that certificate assertions are active.")

from collections import Counter
from fractions import Fraction
from itertools import product

Z = (0, 0)


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def scale(k, x):
    return (k*x[0], k*x[1])


def mul(x, y):
    a, b = x
    c, d = y
    return (a*c + b*d, a*d + b*c + b*d)


def total(xs):
    a = b = 0
    for c, d in xs:
        a += c
        b += d
    return (a, b)


def half(x):
    assert x[0] % 2 == x[1] % 2 == 0
    return (x[0]//2, x[1]//2)


def mm(left, right):
    return tuple(half(total(mul(left[3*i+k], right[3*k+j]) for k in range(3)))
                 for i in range(3) for j in range(3))


def transpose(mat):
    return tuple(mat[3*j+i] for i in range(3) for j in range(3))


def diag(v):
    return tuple((2*v[i], 0) if i == j else Z for i in range(3) for j in range(3))


I = diag((1, 1, 1))
C = tuple((2, 0) if i == (j+1) % 3 else Z for i in range(3) for j in range(3))
F = ((-1, 1), (0, -1), (1, 0),
     (0, 1), (1, 0), (-1, 1),
     (-1, 0), (-1, 1), (0, 1))
V4 = [diag(s) for s in product([-1, 1], repeat=3) if s[0]*s[1]*s[2] == 1]


def powers(mat, order):
    seq = [I]
    for _ in range(1, order):
        seq.append(mm(seq[-1], mat))
    assert mm(seq[-1], mat) == I
    return seq


fp = powers(F, 5)
cp = powers(C, 3)
G = [mm(mm(f, c), sign) for f in fp for c in cp for sign in V4]
assert len(set(G)) == len(G) == 60
idx = {g: i for i, g in enumerate(G)}
# Closure and inverses, hence an actual group acting by orthogonal matrices.
table = [[idx[mm(g, h)] for h in G] for g in G]
assert all(mm(g, transpose(g)) == I for g in G)
for f in fp[1:]:
    cyclic_diagonal_sums = [total(mul(f[3*i+(i+j)%3], f[3*i+(i+j)%3])
                                  for i in range(3)) for j in range(3)]
    assert cyclic_diagonal_sums == [(4, 0)]*3

traces = [half(total((g[0], g[4], g[8]))) for g in G]
tr_order = [(3, 0), (-1, 0), Z, (0, 1), (1, -1)]
assert [Counter(traces)[t] for t in tr_order] == [1, 15, 20, 12, 12]
class_id = [tr_order.index(t) for t in traces]
dims = [1, 3, 3, 4, 5]
chars = [[(1, 0)]*5,
         [(3, 0), (-1, 0), Z, (0, 1), (1, -1)],
         [(3, 0), (-1, 0), Z, (1, -1), (0, 1)],
         [(4, 0), Z, (1, 0), (-1, 0), (-1, 0)],
         [(5, 0), (1, 0), (-1, 0), Z, Z]]
coeff = [[scale(dim, row[k]) for k in class_id] for dim, row in zip(dims, chars)]
for i, g in enumerate(G):
    assert class_id[i] == class_id[idx[transpose(g)]]
    assert all(class_id[table[i][j]] == class_id[table[j][i]] for j in range(60))
    assert (total(row[i] for row in coeff) == ((60, 0) if g == I else Z))

# Check the group-ring products of the unnormalized projectors 60*P.
for k, a in enumerate(coeff):
    for ell, b in enumerate(coeff):
        convolution = [Z]*60
        for i in range(60):
            for j in range(60):
                h = table[i][j]
                convolution[h] = add(convolution[h], mul(a[i], b[j]))
        assert convolution == ([scale(60, v) for v in a] if k == ell else [Z]*60)

# Direct cross-check on the first two coefficients of the actual projected
# product seed D tensor e_z. Work in the basis 1,omega, with omega^2=-1-omega.
# Each raw entry is sum_g dim*chi(g) sum_i g_{j,i}g_{z,i}g_{j,z} omega^i /480.
def off_diagonal(projector, j):
    bins = [total(mul(a, mul(mul(g[3*j+i], g[6+i]), g[3*j+2]))
                  for g, a in zip(G, projector)) for i in range(3)]
    return (add(bins[0], scale(-1, bins[2])), add(bins[1], scale(-1, bins[2])))


def real_product(u, v):
    # Twice Re(conj(a+b*omega)(c+d*omega)).
    a, b = u
    c, d = v
    return total((scale(2, mul(a, c)), scale(2, mul(b, d)),
                  scale(-1, mul(a, d)), scale(-1, mul(b, c))))


def convert(x):
    return (Fraction(x[0], 3*480**2), Fraction(x[1], 3*480**2))


col_grams = []
for proj in coeff[1:]:
    a, b = [off_diagonal(proj, j) for j in (0, 1)]
    assert mul(a[0], b[1]) == mul(a[1], b[0])  # real cross term
    col_grams.append(tuple(convert(real_product(u, v)) for u,v in ((a,a),(a,b),(b,b))))

def pair(a,b,c):
    return (Fraction(a,c), Fraction(b,c))

# With q=(1+sqrt(5))/10=phi/5, m=(sqrt(5)-1)/10=(phi-1)/5,
# u=(3-sqrt(5))/15=(4-2phi)/15, n=(3+sqrt(5))/15=(2+2phi)/15,
# these are (p^2,p^2,p^2), (q^2,-qm,m^2), (u^2,un,n^2), (h^2,-h^2,h^2).
expected = [(pair(3,0,50), pair(3,0,50), pair(3,0,50)),
            (pair(1,1,25), pair(-1,0,25), pair(2,-1,25)),
            (pair(20,-12,225), pair(4,0,225), pair(8,12,225)),
            (pair(1,0,18), pair(-1,0,18), pair(1,0,18))]
assert col_grams == expected
print("Verified the 15-state product orbit, 60-element group, five mutually")
print("orthogonal class projectors, and the four projected seed Gram matrices.")


# Rational interval bounds in the continuous part of the proof.
from fractions import Fraction as F
from math import isqrt


class Box:
    """Closed interval with exact rational endpoints."""

    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    def __add__(self, other):
        y = box(other)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        y = box(other)
        products = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return Box(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = box(other)
        assert y.lo > 0
        return self * Box(1/y.hi, 1/y.lo)

    def __rtruediv__(self, other):
        return box(other) / self


def box(x):
    return x if isinstance(x, Box) else Box(x)


def root(n):
    den = 10**8
    k = isqrt(n * den**2)
    return Box(F(k, den), F(k+1, den))


def below(x, y):
    assert box(x).hi < box(y).lo


p, q, m = root(6)/10, (1+root(5))/10, (root(5)-1)/10
u, n, h = (3-root(5))/15, (3+root(5))/15, root(2)/6
amax = 1/root(3)
first_lo, first_hi = q-p, q+p
second_lo, second_hi = h-u, h+u
below(0, first_lo)
below(0, second_lo)
below(first_lo, second_lo)
below(second_hi, first_hi)
below(amax, first_hi+second_hi)
below(first_lo+second_lo, first_hi-second_lo)
# Thus the joining triangle can be degenerate everywhere, and l2=second_hi
# is always feasible (its two remaining sides cover the needed radii).
t = m+h
below(n-p, t)
below(t, n+p)
a_high = q+h+(t*t+p*p-n*n)/(2*t)+(u/n)*(t*t+n*n-p*p)/(2*t)
below(F(69,100), a_high)
below(amax, F(69,100))
# High |b| at small R
low_t = p+u
below(q-h, low_t)
below(h, q)
below(m, q)
b_real = p+n+((m/q+1)*low_t*low_t+(m/q-1)*(q*q-h*h))/(2*low_t)
below(F(74,100), b_real)
below(1/root(2), F(74,100))
cut = q+h-p-u
below(0, cut)
below(cut, amax)
# High |b| at large R
L, M = q+h-u, m+n+h
below(p, L)
below(amax, L+p)
b_sq = p*p+M*M+(M/L)*(p*p+L*L-F(1,3))
below(F(54,100), b_sq)
print("All covering inequalities verified by integer square roots and rational intervals.")

below(n-p, h-m)
below(h+m, n+p)
below(h-m, h+m)
print("Verified nesting of both length intervals on the b=0 locus.")
