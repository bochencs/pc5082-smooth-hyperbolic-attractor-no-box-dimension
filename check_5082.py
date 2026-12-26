"""Small exact controls for the hyperbolic attractor construction.
The theorem uses a much larger, fixed Q. These are local identity checks.
"""
from fractions import Fraction
from functools import cmp_to_key
from itertools import product
from math import factorial


# In the basis 1,beta with beta^2=Q*beta-1.
def multiply(pair, other, Q):
    a, b = pair
    c, d = other
    return (a*c-b*d, a*d+b*c+Q*b*d)


def add_vectors(first, second):
    return tuple(x+y for x, y in zip(first, second))


def sign(pair, Q):
    # Twice the number equals t - b*sqrt(Q^2-4).
    a, b = pair
    t = 2*a+Q*b
    if b == 0:
        return (t > 0)-(t < 0)
    if t*b <= 0:
        return -1 if b > 0 else 1
    difference = t*t-b*b*(Q*Q-4)
    return 1 if b*difference > 0 else -1


# Prefix vector columns hold two entries each for x, its t coefficient, y, z.
Q = 13
m, ell = 3, 41
zero = (0,)*8
weights = [zero]
for col in range(8):
    for direction in (1, -1):
        weights.append(tuple(direction if j == col else 0 for j in range(8)))
opposite = [weights.index(tuple(-a for a in w)) for w in weights]
common = [0]
for i in range(1, len(weights)):
    common.extend((i, opposite[i]))
for a, b, c in product(range(m), range(m), range(ell)):
    path = [1]*a+[5]*b+[13]*c
    common.extend(path+[0]+[opposite[j] for j in reversed(path)])
for d in range(m):
    common.extend([9]*d+[0]+[10]*d)
words = []
for e, w in enumerate(weights):
    tail = []
    if e:
        col = (e-1)//2
        i = (col//2)*4+1
        exponent = 1+(col % 2)+(col >= 6)
        if exponent == 1:
            tail = [i+2]
        elif exponent == 2:
            tail = [i+2]*Q+[i+1]
        else:
            tail = [i+2]*(Q*Q-1)+[i+1]*Q
        if e % 2 == 0:
            tail = [opposite[j] for j in tail]
    words.append(common+tail)
D = max(map(len, words))+1
coordinates = [set(), set(), set()]
selected = set()
for e, word in enumerate(words):
    word.extend([0]*(D-len(word)))
    assert word[0] == word[-1] == 0
    assert set(word) == set(range(17))
    prefix = zero
    for digit in word:
        x, y, z = prefix[:4], prefix[4:6], prefix[6:8]
        assert not any(y) or not any(x+z)
        for seen, item in zip(coordinates, (x, y, z)):
            seen.add(item)
        if e == 0 and digit == 0:
            selected.add(prefix)
        prefix = add_vectors(prefix, weights[digit])
    # This also tests matching of the terminal seam.
    expected = []
    for j in (0, 2, 4, 6):
        expected.extend(multiply(weights[e][j:j+2],
                                 (0, 1) if j < 6 else (-1, Q), Q))
    assert prefix == tuple(expected)
for a, b, c in product(range(m), range(m), range(ell)):
    assert (a, 0, b, 0, 0, 0, c, 0) in selected
for d in range(m):
    assert (0, 0, 0, 0, d, 0, 0, 0) in selected
assert all(len(s) < 16*(Q-1)**power
           for s, power in zip(coordinates, (2, 1, 2)))
print(f"{17*D} prefixes, 17 terminal seams, and every chosen translation passed")


# Check two conjugate coordinates for the Liouville approximants, including
# a scale with six digits. Sorting uses the exact order of the quadratic field.
Q = 9
powers = [(1, 0)]
for _ in range(14):
    powers.append(multiply(powers[-1], (0, 1), Q))
parameter = (0, 0)
for h in range(1, 4):
    n = factorial(h)
    parameter = add_vectors(parameter, powers[n])
    for k in ([n, 6] if h == 2 else [n]):
        digits = {(0, 0)}
        for i in range(k):
            digits = digits | {add_vectors(x, powers[i]) for x in digits}
        mixed = {add_vectors(x, multiply(y, parameter, Q))
                 for x, y in product(digits, repeat=2)}
        if k > n:
            assert len(mixed) < 4**k
            print(f"off-resonance exact overlap control: {len(mixed)} of {4**k}")
            continue
        assert len(mixed) == 4**n

        def compare(first, second):
            return sign((first[0]-second[0], first[1]-second[1]), Q)

        ordered = sorted(mixed, key=cmp_to_key(compare))
        for u, v in zip(ordered, ordered[1:]):
            a, b = v[0]-u[0], v[1]-u[1]
            assert abs(a*a+Q*a*b+b*b) >= 1
            assert sign((2*a-powers[2*n][0], 2*b-powers[2*n][1]), Q) >= 0
        print(f"{len(ordered)} distinct first coordinates at n={n} passed")


# Independent checks of the constants at the scale used in the theorem.
Q = 2**128
assert Q-1 > 2**127
assert (Q-1)**2 < Q*Q-4 < Q*Q
assert Q**2+17+4*Q+8 < 16*(Q-1)**2
assert Q+17+2*Q+4 < 16*(Q-1)
assert Q**2+17+2*Q**2+4*Q < 16*(Q-1)**2
assert 42*Fraction(1, 100**99) < 4
assert Fraction(101,100)+Fraction(9,4)+Fraction(5,127) < Fraction(330,100)
assert 1+Fraction(5,2)-Fraction(6,127) > Fraction(345,100)
print("fixed-parameter margins and cardinality constants passed")

# The stronger thresholds on a single local stable section and the full set.
# In the weighted type estimate, J(2k)-J(k) counts F sites in the second half.
for blocks, k in product(range(1, 5), range(1, 12)):
    for first, second in product(range(blocks*k+1), repeat=2):
        all_F = first+second
        free_y = 2*blocks*k-all_F
        free_z = first
        assert free_y+free_z <= 3*blocks*k
        assert free_y+2*free_z == 2*blocks*k+first-second
        if first > second:
            assert Fraction(first, k) > Fraction(all_F, 2*k)
assert Fraction(201, 100)+Fraction(7,127) < Fraction(207,100)
assert Fraction(9,4)-Fraction(21,4*127) > Fraction(220,100)
assert Fraction(1,4)-Fraction(11,127)-Fraction(1,100) > Fraction(15,100)
assert Fraction(1,4)-Fraction(49,4*127)-Fraction(1,100) > Fraction(14,100)
print("type-count exponents and Hausdorff and box gap margins passed")
