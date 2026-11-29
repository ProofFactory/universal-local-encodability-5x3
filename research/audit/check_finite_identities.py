"""Verify the finite identities in Sections 2–3 of the 5 × 3 construction.

Run with Python 3.7 or later: python3 check_finite_identities.py
Only the standard library is used. No input files or network access are needed.

Each stored matrix is twice the rotation it denotes. Its entries belong to
Z[φ], where φ² = φ + 1. A pair (a, b) of such entries represents a + bω,
with ω² = -1 - ω. All tests use exact integer arithmetic.
"""
from collections import Counter
from dataclasses import dataclass
from itertools import product


if not __debug__:
    raise SystemExit("Exact checks require assertions. Run Python without -O or -OO.")


@dataclass(frozen=True)
class Gold:
    """The algebraic integer a + bφ."""

    a: int
    b: int = 0

    def __add__(self, other):
        return Gold(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        return Gold(self.a - other.a, self.b - other.b)

    def __mul__(self, other):
        return Gold(
            self.a * other.a + self.b * other.b,
            self.a * other.b + self.b * other.a + self.b * other.b,
        )

    def divide_exactly(self, divisor):
        assert self.a % divisor == 0 and self.b % divisor == 0
        return Gold(self.a // divisor, self.b // divisor)


ZERO, ONE, TWO, PHI = Gold(0), Gold(1), Gold(2), Gold(0, 1)
AXES = range(3)
IDENTITY = ((TWO, ZERO, ZERO), (ZERO, TWO, ZERO), (ZERO, ZERO, TWO))
CYCLE = ((ZERO, ZERO, TWO), (TWO, ZERO, ZERO), (ZERO, TWO, ZERO))
FIVEFOLD = (
    (PHI - ONE, ZERO - PHI, ONE),
    (PHI, ONE, PHI - ONE),
    (ZERO - ONE, PHI - ONE, PHI),
)


def dot(left, right):
    return sum((a * b for a, b in zip(left, right)), ZERO)


def transpose(matrix):
    return tuple(zip(*matrix))


def compose(left, right):
    columns = transpose(right)
    return tuple(tuple(dot(row, col).divide_exactly(2) for col in columns) for row in left)


def determinant(matrix):
    (a, b, c), (d, e, f), (g, h, i) = matrix
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    return det.divide_exactly(8)


def powers(matrix, order):
    result = [IDENTITY]
    for _ in range(1, order):
        result.append(compose(result[-1], matrix))
    assert len(set(result)) == order and compose(result[-1], matrix) == IDENTITY
    return result


def check_group():
    stabilizer = []
    for x, y in product((1, -1), repeat=2):
        stabilizer.append(
            ((Gold(2*x), ZERO, ZERO), (ZERO, Gold(2*y), ZERO), (ZERO, ZERO, Gold(2*x*y)))
        )
    five = powers(FIVEFOLD, 5)
    three = powers(CYCLE, 3)
    representatives = [compose(f, c) for f, c in product(five, three)]
    group = [compose(rep, h) for rep, h in product(representatives, stabilizer)]
    index = {g: i for i, g in enumerate(group)}
    assert len(index) == len(group) == 60
    assert all(compose(g, transpose(g)) == IDENTITY and determinant(g) == ONE for g in group)
    # A lookup failure here would also disprove closure.
    table = [[index[compose(g, h)] for h in group] for g in group]
    print("Group: 60 distinct proper rotations and 3,600 verified products.")
    return group, table, representatives, five


def check_icosahedron(group):
    # Cyclic permutations of (0, ±1, ±φ) give a regular icosahedron.
    vertices = set()
    for sign_y, sign_z in product((1, -1), repeat=2):
        x, y, z = ZERO, Gold(sign_y), Gold(0, sign_z)
        vertices.update(((x, y, z), (z, x, y), (y, z, x)))
    assert len(vertices) == 12
    for v in vertices:
        orbit = {tuple(dot(row, v).divide_exactly(2) for row in g) for g in group}
        assert orbit == vertices
        distances = Counter()
        for w in vertices:
            diff = tuple(a - b for a, b in zip(v, w))
            distances[dot(diff, diff)] += 1
        assert distances == {ZERO: 1, Gold(4): 5, Gold(4, 4): 5, Gold(8, 4): 1}
    # The image of one ordered edge determines a proper rotation: its endpoint
    # vectors are independent. There are 12 × 5 possible target ordered edges.
    print("Icosahedron: all 60 rotations preserve its 12 vertices and 30 edges.")


def omega_reduce(terms):
    """Reduce s0 + s1ω + s2ω² to a pair."""
    return terms[0] - terms[2], terms[1] - terms[2]


def cyclic_square_sums(matrix):
    return [
        sum((matrix[i][(i+d) % 3] * matrix[i][(i+d) % 3] for i in AXES), ZERO)
        for d in AXES
    ]


def check_seed_orbit(representatives, five):
    for g in five[1:]:
        assert cyclic_square_sums(g) == [Gold(4)] * 3
    for i, j in product(range(15), repeat=2):
        g = compose(transpose(representatives[i]), representatives[j])
        # The triple product of entries of 2g contributes 8; D contributes
        # the denominator 3. The following pair is 24 times the true overlap.
        overlap = tuple(g[2][2] * v for v in omega_reduce(cyclic_square_sums(g)))
        assert overlap == (Gold(24 if i == j else 0), ZERO), (i, j, overlap)
    print("Orbit: all 225 entries of the Gram matrix agree with the identity.")


def check_projectors(group, table):
    traces = [sum((g[i][i] for i in AXES), ZERO).divide_exactly(2) for g in group]
    classes = [Gold(3), Gold(-1), ZERO, PHI, ONE - PHI]
    assert Counter(traces) == dict(zip(classes, (1, 15, 20, 12, 12)))
    characters = [
        [ONE, ONE, ONE, ONE, ONE],
        classes,
        [Gold(3), Gold(-1), ZERO, ONE - PHI, PHI],
        [Gold(4), ZERO, ONE, Gold(-1), Gold(-1)],
        [Gold(5), ONE, Gold(-1), ZERO, ZERO],
    ]
    weights = [[row[0] * row[classes.index(t)] for t in traces] for row in characters]
    for k, g in enumerate(group):
        assert sum((row[k] for row in weights), ZERO) == Gold(60 if g == IDENTITY else 0)
    for r, s in product(range(5), repeat=2):
        convolution = [ZERO] * 60
        for i, j in product(range(60), repeat=2):
            k = table[i][j]
            convolution[k] += weights[r][i] * weights[s][j]
        expected = [Gold(60) * v for v in weights[r]] if r == s else [ZERO] * 60
        assert convolution == expected, (r, s)
    # For a rotation of trace t, tr(Sym² g) = t² - t. The invariant
    # trace direction contributes 1, and the second tensor factor contributes t.
    ranks = [
        sum((w * t * (t*t - t - ONE) for w, t in zip(row, traces)), ZERO).divide_exactly(60)
        for row in weights
    ]
    assert ranks == [Gold(n) for n in (0, 3, 3, 4, 5)]
    print("Projectors: trace frequencies, identity sum and 1,500 convolution entries verified.")
    print("Projector ranks:", [rank.a for rank in ranks])
    return weights


def scaled_coordinate(group, weights, j):
    # This is (480 / sqrt(2/3)) c_rj. The 480 is 60 times the denominator
    # 8 of the three rotation entries in each summand of equation (4).
    terms = []
    for k in AXES:
        terms.append(sum(
            (w * g[j][2] * g[j][k] * g[2][k] for w, g in zip(weights, group)),
            ZERO,
        ))
    return omega_reduce(terms)


def hermitian(x, y):
    # Conjugate x and multiply by y using ω³ = 1 and conjugate(ω) = ω².
    a, b = x
    c, d = y
    return omega_reduce((a*c + b*d, a*d, b*c))


def check_coordinates(group, weights):
    coefficients = [[scaled_coordinate(group, row, j) for j in (0, 1)] for row in weights]
    assert coefficients[0] == [(ZERO, ZERO)] * 2
    for column in zip(*coefficients):
        assert tuple(sum(component, ZERO) for component in zip(*column)) == (ZERO, ZERO)

    # q = φ/5, m = (φ-1)/5, u = (4-2φ)/15, n = (2+2φ)/15.
    # Each target is a common denominator and three numerators, for
    # |c_x|², conjugate(c_x)c_y, |c_y|² in that order.
    q, m = PHI, PHI - ONE
    u, n = Gold(4, -2), Gold(2, 2)
    targets = [
        (50, (Gold(3), Gold(3), Gold(3))),
        (25, (q*q, ZERO - q*m, m*m)),
        (225, (u*u, u*n, n*n)),
        (18, (ONE, ZERO - ONE, ONE)),
    ]
    for (x, y), (denominator, numerators) in zip(coefficients[1:], targets):
        computed = (hermitian(x, x), hermitian(x, y), hermitian(y, y))
        for (constant, omega_term), expected in zip(computed, numerators):
            assert omega_term == ZERO
            # The square of the coordinate scale is 480² × 3/2 = 345600.
            assert Gold(denominator) * constant == Gold(345600) * expected
    print("Coordinates: 12 Hermitian products verified; both column sums vanish.")
    print("Scaled x, y by row. ((a,b),(c,d)) denotes (a+bφ)+(c+dφ)ω.")
    for r, row in enumerate(coefficients[1:], start=1):
        print(r, [((a.a, a.b), (b.a, b.b)) for a, b in row])


def main():
    group, table, representatives, five = check_group()
    check_icosahedron(group)
    check_seed_orbit(representatives, five)
    weights = check_projectors(group, table)
    check_coordinates(group, weights)


if __name__ == "__main__":
    main()
