"""Checks for sections 5-7: characters of S_3 wr Gamma from colorings, and the
faithfulness trick of Proposition 7.2.  Exact rational arithmetic and permutation matrices.
Adapted from the independent checks by Claude."""
import itertools, random
from fractions import Fraction as Fr


# S_3 as permutations of (0,1,2)
S3 = list(itertools.permutations(range(3)))
e = (0, 1, 2)
def mul(p, q): return tuple(p[q[i]] for i in range(3))      # p after q
def inv(p): return tuple(sorted(range(3), key=lambda i: p[i]))
def sign(p): return -1 if sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3)) % 2 else 1
def fix(p): return sum(p[i] == i for i in range(3))
chars = {'1': lambda p: Fr(1), 'eps': lambda p: Fr(sign(p)), 'rho': lambda p: Fr(fix(p), 2) - Fr(1, 2)}

t, c = (1, 0, 2), (1, 2, 0)
print("character table (1, transposition, 3-cycle):")
for k, f in chars.items():
    print(f"  {k:4s}", " ".join(str(f(x)) for x in (e, t, c)))
# Orthogonality of ordinary characters, and the sum of squared dimensions.
dims = {'1': 1, 'eps': 1, 'rho': 2}
for i in chars:
    for j in chars:
        assert sum(chars[i](p)*chars[j](p) for p in S3)*dims[i]*dims[j] == 6*(i==j)
assert sum(d*d for d in dims.values()) == len(S3)
print("  Plancherel sum d^2/|G| =", sum(Fr(d * d, 6) for d in dims.values()))

# Bernoulli coloring with r=s=1/6, t=2/3: the single-position average is delta_e
w = {'1': Fr(1, 6), 'eps': Fr(1, 6), 'rho': Fr(2, 3)}
avg = {x: sum(w[k] * chars[k](x) for k in chars) for x in S3}
print("Bernoulli(1/6,1/6,2/3) average on S_3:", [str(v) for v in sorted(set(avg.values()))], " value at identity:", avg[e])
assert all(avg[x] == (1 if x == e else 0) for x in S3)
# value at a 3-cycle for a law with P(rho)=q (Prop 6.1)
for q in (Fr(1, 3), Fr(1, 2), Fr(1)):
    r = (1 - q) / 2
    val = r * 1 + r * 1 + q * chars['rho'](c)
    assert val == 1 - Fr(3, 2) * q
print("Prop 6.1: 3-cycle value 1 - 3q/2 confirmed")

# Gamma = Z, positions in a window; laws: Bernoulli (r,s,t) and period-2 alternating (1 on even, rho on odd, or reverse)
W = range(-3, 4)
def law_bernoulli(r, s, tt):
    def eta(b):   # b: dict position -> perm
        out = Fr(1)
        for j, x in b.items():
            out *= r * chars['1'](x) + s * chars['eps'](x) + tt * chars['rho'](x)
        return out
    return eta
def law_alternating(b):
    tot = Fr(0)
    for parity in (0, 1):
        out = Fr(1)
        for j, x in b.items():
            out *= chars['1'](x) if (j - parity) % 2 == 0 else chars['rho'](x)
        tot += out / 2
    return tot

# group S_3 wr Z: element (b, g), b a dict with finite support, g an integer; (b,g)(c,h) = (b (g.c), g+h)
def gmul(x, y):
    b, g = x; cc, h = y
    out = dict(b)
    for j, p in cc.items():
        out[j + g] = mul(out.get(j + g, e), p)
    return ({j: p for j, p in out.items() if p != e}, g + h)
def ginv(x):
    b, g = x
    return ({j - g: inv(p) for j, p in b.items()}, -g)
def chi(eta, x):
    b, g = x
    return eta(b) if g == 0 else Fr(0)

print("alternating coloring (Prop 6.3): chi(t_0) =", chi(law_alternating, ({0: t}, 0)),
      " chi(t_1) =", chi(law_alternating, ({1: t}, 0)),
      " chi(t_0 t_1) =", chi(law_alternating, ({0: t, 1: t}, 0)),
      " chi(t_0 t_2) =", chi(law_alternating, ({0: t, 2: t}, 0)))

assert [law_alternating(b) for b in ({0:t}, {1:t}, {0:t,1:t}, {0:t,2:t})] == [Fr(1,2),Fr(1,2),0,Fr(1,2)]

def psd_rank(A):
    """Check PSD and return rank by symmetric elimination over the rationals."""
    n = len(A)
    assert all(len(row) == n for row in A)
    assert all(A[i][j] == A[j][i] for i in range(n) for j in range(i))
    B = [list(map(Fr, row)) for row in A]
    rank = 0
    for i in range(n):
        pivot = B[i][i]
        assert pivot >= 0
        if not pivot:
            # A zero diagonal of a PSD matrix forces the corresponding row to vanish.
            assert not any(B[i][i:])
            continue
        rank += 1
        for j in range(i+1, n):
            if not B[j][i]:
                continue
            ratio = B[j][i] / pivot
            for k in range(i+1, n):
                B[j][k] -= ratio * B[i][k]
    return rank

random.seed(1)
def rand_elt():
    b = {j: random.choice(S3) for j in random.sample(list(W), random.randint(0, 3))}
    return ({j: p for j, p in b.items() if p != e}, random.randint(-2, 2))
for name, eta in [("Bernoulli(0.2,0.3,0.5)", law_bernoulli(Fr(1, 5), Fr(3, 10), Fr(1, 2))),
                  ("alternating", law_alternating)]:
    xs = [rand_elt() for _ in range(70)]
    G = [[chi(eta, gmul(ginv(a), b)) for b in xs] for a in xs]
    assert all(chi(eta, gmul(a,b)) == chi(eta, gmul(b,a)) for a in xs for b in xs)
    rank = psd_rank(G)
    print(f"Theorem 5.3, {name}: central on the sample, 70x70 Gram matrix PSD, rank {rank}")

# The permutation representation of S_3 is 1 + rho. For Z_2 the swap is
# equivalent to diag(1,-1). Encode each tensor product matrix exactly via
# its permutation of basis vectors, including the regular shift on Z_m.
def padded_check(B, m):
    d = len(B[0])
    basis = list(itertools.product(range(d), repeat=m))
    place = {v: i for i,v in enumerate(basis)}
    elements = list(itertools.product(itertools.product(B, repeat=m), range(m)))

    def action(bs, g):
        cols = []
        for v in basis:
            target = tuple(bs[j][v[(j-g) % m]] for j in range(m))
            cols.extend(m*place[target] + (i+g) % m for i in range(m))
        return tuple(cols)

    def product(x, y):
        bs, g = x
        cs, h = y
        return (tuple(tuple(bs[j][a] for a in cs[(j-g) % m]) for j in range(m)),
                (g+h) % m)

    matrices = {x: action(*x) for x in elements}
    ident = tuple(range(m * d**m))
    assert all(tuple(sorted(p)) == ident for p in matrices.values())
    # One lamp at the origin and the cyclic shift generate the group.
    generators = [((a,)+(B[0],)*(m-1),0) for a in B] + [((B[0],)*m,1)]
    for x, p in matrices.items():
        for y in generators:
            assert tuple(p[i] for i in matrices[y]) == matrices[product(x,y)]
    kernel = sum(p == ident for p in matrices.values())
    assert kernel == 1 and len(set(matrices.values())) == len(elements)
    print(f"Prop 7.2, S_{d} wr Z_{m}: {len(elements)} elements, padded kernel size {kernel}")

for m in (2, 3):
    padded_check(S3, m)

# Without padding, the lamp action is scalar and only parity is seen.
# For g != 0 the regular shift factor is never scalar.
scalar_kernel = [(a,b,g) for a,b,g in itertools.product(range(2),repeat=3)
                 if g == 0 and (-1)**(a+b) == 1]
assert scalar_kernel == [(0,0,0), (1,1,0)]
print("Z_2 wr Z_2 with scalar lamps: kernel size", len(scalar_kernel))
padded_check(list(itertools.permutations(range(2))), 2)
