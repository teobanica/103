"""Checks for sections 11-12: denominators of rational rotations, and the
spinor norm.  Exact rational arithmetic throughout (SymPy).
Adapted from the independent checks by Claude."""
import itertools, random
from fractions import Fraction as Fr
from math import gcd, isqrt
from sympy import Matrix, eye, factorint, sqrt_mod, I, simplify

def v2(q):
    q = Fr(q)
    if q == 0: return 10**9
    n, d, k = q.numerator, q.denominator, 0
    while n % 2 == 0: n //= 2; k += 1
    while d % 2 == 0: d //= 2; k -= 1
    return k

# Lemma 11.2: primitive solutions of a_1^2+...+a_n^2 = d^2 with 4 | d
print("Lemma 11.2: primitive solutions with 4 | d, d <= 24")
for n in range(2, 6):
    found = []
    for d in range(4, 25, 4):
        for a in itertools.combinations_with_replacement(range(d + 1), n):
            if sum(x * x for x in a) == d * d:
                g = d
                for x in a: g = gcd(g, x)
                if g == 1: found.append((a, d))
    assert len(found) == (108 if n == 5 else 0)
    print(f"  n={n}: {len(found)} found" + (f", e.g. {found[0]}" if found else ""))

# anisotropy over Q_2 behind the lemma: sum of n squares = 0 mod 8 with some odd entry
for n in range(2, 6):
    ok = [a for a in itertools.product(range(8), repeat=n) if any(x % 2 for x in a) and sum(x * x for x in a) % 8 == 0]
    assert len(ok) == (2560 if n == 5 else 0)
    print(f"  n={n}: residues mod 8 with an odd entry and sum of squares = 0 (8): {len(ok)}")

def refl(v):
    v = Matrix(v)
    return eye(len(v)) - 2 * v * v.T / (v.T * v)[0]

random.seed(2)
def rand_rotation(n, k=6):
    g = eye(n)
    for _ in range(2 * k):
        v = [random.randint(-3, 3) for _ in range(n)]
        while not any(v):
            v = [random.randint(-3, 3) for _ in range(n)]
        g = g * refl(v)
    assert g.T * g == eye(n) and g.det() == 1
    return g

# Theorem 11.3: in dimension <= 4 all entries have 2-adic valuation >= -1
print("Theorem 11.3: minimal 2-adic valuation of entries of random rational rotations")
for n in (3, 4, 5):
    worst = min(min(v2(Fr(int(x.p), int(x.q))) for x in rand_rotation(n)) for _ in range(40))
    if n <= 4: assert worst >= -1
    print(f"  n={n}: {worst}")
# products in dimension 5: the column (3,2,1,1,1)/4 and its powers
v = Matrix([3, 2, 1, 1, 1]) / 4
r = refl(Matrix([1, 0, 0, 0, 0]) - v)
g = r * refl([0, 0, 0, 0, 1])       # orthogonal, det 1
assert g.T * g == eye(5) and g.det() == 1
print("  dimension 5 example: first column of g =", list(g[:, 0]), " det =", g.det())
assert g[:,0] == v
# Proof in section 11 uses the trace on the moving plane.
assert g.trace() - 3 == -Fr(3,2)
h = eye(5)
a = [2, -3]
for k in range(1, 21):
    h = h*g
    if k > 1:
        a.append(-3*a[-1] - 4*a[-2])
    assert a[k] == 2**k*(h.trace()-3) and a[k] % 2 == 1
    assert h.trace().q == 2**k
print("  exact denominator of Tr(g^k) = 2^k for k = 1,...,20")
gs = [g, g * rand_rotation(5, 2), rand_rotation(5, 2) * g]
h = eye(5)
for k in range(1, 6):
    h = h * gs[k % 3]
    print(f"    product of {k} factors (g and random rotations): minimal 2-adic valuation {min(v2(Fr(int(x.p), int(x.q))) for x in h)}")

# spinor norm: product of <v,v> over a reflection decomposition, modulo squares
def sqfree(q):
    q = Fr(q); assert q > 0
    out = 1
    for p, e in factorint(q.numerator * q.denominator).items():
        if e % 2: out *= p
    return out
def decompose(g, order):
    """Cartan-Dieudonne: returns vectors v_1..v_k with g = r_{v_1}...r_{v_k}."""
    n = g.shape[0]; h = g; vs = []
    for i in order:
        ei = eye(n)[:, i]
        if h[:, i] != ei:
            v = h[:, i] - ei
            h = refl(v) * h; vs.append(v)
    assert h == eye(n)
    return vs
def theta(vs):
    out = Fr(1)
    for v in vs: out *= Fr(int((v.T * v)[0].p), int((v.T * v)[0].q))
    return sqfree(out)
print("spinor norm comparison: 3 decompositions of random rotations")
for n in (5, 6):
    agree = 0
    for _ in range(12):
        g = rand_rotation(n, 3)
        a = theta(decompose(g, range(n)))
        perm = list(range(n)); random.shuffle(perm)
        b = theta(decompose(g, perm))
        k = refl([1, 2, 0, 0, 0] + [0] * (n - 5)) * refl([0, 1, 1, 3, 0] + [0] * (n - 5))
        c = theta(decompose(g * k, range(n)) + decompose(k.inv(), range(n)))
        agree += (a == b == c)
    assert agree == 12
    print(f"  n={n}: {agree}/12 agree")
n = 5
e_ = lambda i: [1 if j == i else 0 for j in range(n)]
half = refl(e_(0)) * refl(e_(1))
quarter = refl([1, -1, 0, 0, 0]) * refl(e_(0))
cyc = refl([1, -1, 0, 0, 0]) * refl([0, 1, -1, 0, 0])
assert [theta(decompose(u,range(n))) for u in (half,quarter,cyc)] == [1,2,1]
print("  half-turn:", list(half.diagonal()), " theta =", theta(decompose(half, range(n))))
print("  quarter-turn: e1 ->", list(quarter[:, 0]), " theta =", theta(decompose(quarter, range(n))))
print("  3-cycle: theta =", theta(decompose(cyc, range(n))))
def four_squares(m):
    for a in itertools.product(range(isqrt(m) + 1), repeat=4):
        if sum(x * x for x in a) == m: return list(a)
assert [theta(decompose(refl(four_squares(m) + [0]) * refl(e_(0)), range(n))) for m in range(1,31)] == [sqfree(m) for m in range(1,31)]
print("  theta(r_v r_e1) for m = 1..30, v a sum of 4 squares representation:")
print("   ", [theta(decompose(refl(four_squares(m) + [0]) * refl(e_(0)), range(n))) for m in range(1, 31)])
print("   squarefree parts of m:", [sqfree(m) for m in range(1, 31)])

# Lemma 12.1 arithmetic
assert all((sqrt_mod(-1,p)**2+1)%p == 0 for p in (5,13))
print("square roots of -1:", {p: sqrt_mod(-1, p) for p in (5, 13)})
z, w = (3 + 4 * I) / 5, (5 + 12 * I) / 13
print("z = (2+i)/(2-i):", simplify(z - (2 + I) / (2 - I)) == 0, "  w = (3+2i)/(3-2i):", simplify(w - (3 + 2 * I) / (3 - 2 * I)) == 0)
print("|z| = |w| = 1:", simplify(z * z.conjugate()) == 1, simplify(w * w.conjugate()) == 1)
assert simplify(z - (2 + I) / (2 - I)) == simplify(w - (3 + 2 * I) / (3 - 2 * I)) == 0
assert simplify(z * z.conjugate()) == simplify(w * w.conjugate()) == 1

# Proposition 12.4 on the subgroup generated by the quarter-turn and
# the switch at 1. Its four positions remain distinct modulo 3.
assert quarter**2 == half and quarter**4 == eye(5)
assert len({tuple(int(x) % 3 for x in quarter**j) for j in range(4)}) == 4
# A configuration of four switches is encoded by a four-bit mask.
def multiply(x, y):
    b, g = x
    c, h = y
    shifted = ((c << g) | (c >> (4-g))) & 15
    return (b ^ shifted, (g+h) % 4)

group = list(itertools.product(range(16), range(4)))
regular = {x: [multiply(x,y) for y in group] for x in group}
assert all(set(row) == set(group) for row in regular.values())
for x, y in itertools.product(group, repeat=2):
    assert [multiply(x,z) for z in regular[y]] == regular[multiply(x,y)]
s1, sh = (1,0), (4,0)
s = multiply(s1,sh)
assert regular[s] != group and multiply(s,s) == (0,0)
def square_distance(u,v):
    return Fr(2*sum(i != j for i,j in zip(u,v)),len(group))
assert square_distance(regular[s1],regular[sh]) == square_distance(regular[s],group) == 2
print("Prop 12.4 on Z_2 wr Z_4: 64 regular permutations, squared switch distance = 2")
