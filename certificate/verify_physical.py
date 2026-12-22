"""Exact physical-space test for the cuboctahedron certificate. Python 3.9+.
Run python verify_physical.py. Only the accompanying text certificate is used.
"""
from fractions import Fraction
from itertools import product, permutations
from math import comb, factorial, lcm
from pathlib import Path
from collections import Counter


def check(ok, where):
    if not ok:
        raise ValueError(where)


def canonical(v):
    return tuple(sorted(map(abs, v), reverse=True))


def read_mu():
    rows = {}
    for line in Path(__file__).with_name('certificate.txt').read_text(encoding='utf-8').splitlines():
        a, b, c, q = line.split()
        v = int(a), int(b), int(c)
        check(v == canonical(v) and v not in rows, v)
        rows[v] = Fraction(q)
    check(len(rows) == 420, 'orbit count')
    den = lcm(*(q.denominator for q in rows.values()))
    return {v: int(q * den) for v, q in rows.items()}


# Monomial coefficients of 6 B(t - j) on [0,1], with columns j = -1,0,1,2.
P = ((1, 4, 1, 0), (-3, 0, 3, 0), (3, -6, 3, 0), (-1, 3, -3, 1))
D3 = tuple(product(range(4), repeat=3))


def stencil(mu, vertex, signs=(1, 1, 1)):
    # For x_i = vertex_i + signs_i * t_i, use evenness of B.
    return {j: mu.get(canonical(vertex[i] + signs[i]*(j[i]-1) for i in range(3)), 0) for j in D3}


def apply(coeff, axis, matrix):
    # Contract the chosen axis against matrix rows. Missing entries represent 0.
    result = {}
    for k, val in coeff.items():
        if val:
            for i, row in enumerate(matrix):
                if row[k[axis]]:
                    idx = k[:axis] + (i,) + k[axis+1:]
                    result[idx] = result.get(idx, 0) + val * row[k[axis]]
    return result


def tensor(coeff, matrices):
    for axis, matrix in enumerate(matrices):
        coeff = apply(coeff, axis, matrix)
    return coeff


# Exact local test on all eight pieces around a candidate zero.
# In an orthant, P^tensor3 gives powers of |x_i - z_i|. Convert these
# to signed displacement powers first.
E = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def positive(A):
    a, b = A[0][:2]
    d = A[1][1]
    if a <= 0 or a*d - b*b <= 0:
        return False
    if len(A) == 2:
        return True
    c, e, f = [row[2] for row in A]
    return (a*d-b*b)*f + 2*b*c*e - d*c*c - a*e*e > 0


def local_test(coeff, T, normal, m):
    # Test on |x_i - z_i| <= 1/m. normal is an outward coordinate
    # index, or None. The factor m^9 clears denominators.
    check(coeff.get((0, 0, 0), 0) == 0, 'value at zero')
    g = [coeff.get(e, 0) for e in E]
    check(all(sum(a*b for a, b in zip(row, g)) == 0 for row in T), 'tangent gradient')
    scale = [m**(9-k) for k in range(10)]
    if normal is not None:
        upper = g[normal]*scale[0] + sum(abs(v)*k[normal]*scale[sum(k)-1]
                                     for k, v in coeff.items() if sum(k) >= 2)
        if upper >= 0:
            return False
    # H = -Hess at the zero, R bounds the absolute variation entrywise.
    H, R = [[0]*3 for _ in E], [[0]*3 for _ in E]
    for k, v in coeff.items():
        n = sum(k)
        if n < 2:
            continue
        for i, j in product(range(3), repeat=2):
            term = -v*k[i]*(k[j]-int(i == j))*scale[n-2]
            if n == 2:
                H[i][j] += term
            else:
                R[i][j] += abs(term)
    A = [[sum(s[i]*t[j]*H[i][j] for i, j in product(range(3), repeat=2))
          for t in T] for s in T]
    for a, s in enumerate(T):
        # Subtract the absolute row sum of the projected perturbation.
        A[a][a] -= sum(abs(s[i]*t[j])*R[i][j] for t in T for i, j in product(range(3), repeat=2))
    return positive(A)


def neighborhoods(mu):
    # This list is a shortcut only. All other points must pass subdivision.
    zeros = [(4,4,4), (5,5,2), (6,1,1), (7,7,0), (8,6,6), (8,8,8),
             (9,9,2), (10,3,3), (10,10,4), (11,4,3), (12,2,2)]
    result = []
    for z in zeros:
        if sum(z) == 12 and z[0] < 6:
            T, normal = ((1,0,-1), (0,1,-1)), 2
        elif z == (6,1,1):
            T, normal = E[1:], 0
        else:
            T, normal = E, None
        pieces = []
        for s in product((-1, 1), repeat=3):
            coeff = tensor(stencil(mu, z, s), [P]*3)
            pieces.append({k: v*s[0]**k[0]*s[1]**k[1]*s[2]**k[2] for k, v in coeff.items()})
        m = 2
        while not all(local_test(piece, T, normal, m) for piece in pieces):
            m *= 2
            check(m <= 2**20, ('local', z))
        # Projecting to sum x_i = 12 along e_3 costs at most twice the radius.
        r = Fraction(1, 2*m if normal == 2 else m)
        print('zero', z, 'radius', r)
        result.extend((p, r) for p in sorted(set(permutations(z))))
    return result


def cut_coordinates(coeff, e):
    # t3 = e + 2*w - t1 - t2, for w in [0,1].
    result = {}
    for (i, j, k), val in coeff.items():
        for a in range(k+1):
            for b in range(k+1-a):
                for c in range(k+1-a-b):
                    d = k-a-b-c
                    mult = factorial(k)//(factorial(a)*factorial(b)*factorial(c)*factorial(d))
                    idx = (i+a, j+b, c)
                    result[idx] = result.get(idx, 0) + val*mult*(-1)**(a+b)*2**c*e**d
    return result


def bernstein(n):
    # Powers -> Bernstein coefficients, scaled by lcm of denominators.
    scale = lcm(*(comb(n,j) for j in range(n+1)))
    return [[comb(i,j)*(scale//comb(n,j)) for j in range(n+1)] for i in range(n+1)]


def halves(n):
    # Left and right de Casteljau transforms, scaled by 2^n.
    left = [[comb(i,j)*2**(n-i) for j in range(n+1)] for i in range(n+1)]
    return left, [row[::-1] for row in left[::-1]]


MB = {n: bernstein(n) for n in (3,6)}
SPLIT = {n: halves(n) for n in (3,6)}


def cover(cell, co, zeros, stats):
    # Ordinary cells use t1,t2,t3. Cut cells use t1,t2,2*w.
    e = 12 - sum(cell)
    cut = cell[0] < 6 and e in (1,2)
    stats['cut' if cut else 'ordinary'] += 1
    degree = (6,6,3) if cut else (3,3,3)
    mono = tensor(co, [P]*3)
    if cut:
        mono = cut_coordinates(mono, e)
    B = tensor(mono, [MB[n] for n in degree])
    close = [(p,r) for p,r in zeros if all(a <= b <= a+1 for a,b in zip(cell,p))]
    stack = [(B, (Fraction(0),)*3, (Fraction(1), Fraction(1), Fraction(2 if cut else 1)), 0)]
    while stack:
        B, lo, hi, depth = stack.pop()
        stats['depth'] = max(stats['depth'], depth)
        if all(v <= 0 for v in B.values()):
            stats['signed'] += 1
            continue
        lower, upper = lo, hi
        if cut:
            lower = lo[:2] + (e + lo[2] - hi[0] - hi[1],)
            upper = hi[:2] + (e + hi[2] - lo[0] - lo[1],)
            if lower[2] > 1 or upper[2] < 0:
                stats['outside'] += 1
                continue
        if any(all(a+x >= b-r and a+y <= b+r for a,b,x,y in zip(cell,p,lower,upper)) for p,r in close):
            stats['local'] += 1
            continue
        check(depth < 90, ('depth', cell, lo, hi))
        stats['split'] += 1
        i = depth % 3
        mid = (lo[i]+hi[i])/2
        left, right = SPLIT[degree[i]]
        stack.append((apply(B,i,left), lo, hi[:i]+(mid,)+hi[i+1:], depth+1))
        stack.append((apply(B,i,right), lo[:i]+(mid,)+lo[i+1:], hi, depth+1))


def main():
    mu = read_mu()
    zeros = neighborhoods(mu)
    stats = Counter()
    for a in range(max(mu)[0]+2):
        for b in range(a+1):
            for c in range(b+1):
                if a < 6 and a+b+c+3 <= 12:
                    stats['interior'] += 1
                    continue
                cell = a,b,c
                co = stencil(mu, cell)
                if all(x <= 0 for x in co.values()):
                    stats['trivial'] += 1
                else:
                    cover(cell, co, zeros, stats)
    check(stats['signed'] + stats['outside'] + stats['local'] ==
          stats['ordinary'] + stats['cut'] + stats['split'], 'tree count')
    print('EXACT F OK', dict(stats))


if __name__ == '__main__':
    main()
