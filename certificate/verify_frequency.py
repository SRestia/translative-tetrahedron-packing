"""Exact frequency-side certificate (M >= 0). Python 3.10+ and NumPy. Run without -O."""
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product, permutations, combinations_with_replacement
from math import comb, lcm, gcd
from pathlib import Path
import numpy as np

if not __debug__:
    raise SystemExit("Assertions required")
data = Path(__file__).with_name("certificate.txt").read_bytes()
assert sha256(data).hexdigest() == "90544ae7761daa46f14bfa3b7a9ae2a548aebac2bd61135112680985ea24d6d8"
mu = {}
for line in data.decode("ascii").splitlines():
    a,b,c,w = line.split()
    p = tuple(map(int, (a,b,c)))
    assert 13 >= p[0] >= p[1] >= p[2] >= 0 and p not in mu
    mu[p] = Fraction(w)
assert len(mu) == 420 and all(mu.values())
D = lcm(*(w.denominator for w in mu.values()))
N = 13
C = np.zeros((N+1,)*3, dtype=object)
mass = Counter()
moment = Counter()
sites = 0
origin = 0
for p,w in mu.items():
    m = int(D*w)
    for q in set(permutations(p)):
        for x,y,z in product(*(set((i,-i)) for i in q)):
            sites += 1
            C[q] += m
            h = ((y-x)%7, (z-y-5*x)%28)
            mass[h] += m
            for j,v in enumerate((x,y,z)):
                moment[h,j] += v*m
            if max(q) <= 1:
                origin += m * 4**q.count(0)
assert sites == 14423 and origin == 216*D
assert len(mass) == 196 and set(mass.values()) == {D} and not any(moment.values())
print('orbits', len(mu), 'sites', sites, 'f(0)=1 mass=196 cosets and moments OK')

# Cosines t_k=cos(k*pi/14). Prove the isolating intervals using U_13.
S = 2**30
centers = [S,1046820875,967407956,839485162,669467077,465879117,238930034,0]
centers += [-x for x in centers[-2::-1]]
def U(x):
    a,b = 1,2*x
    for _ in range(2,14):
        a,b = b,2*x*b-S*S*a
    return b
assert len(centers)==15 and all(x-y>2 for x,y in zip(centers,centers[1:]))
assert all(U(x-1)*U(x+1)<0 for x in centers[1:-1])

# Matrix from T_i (or its derivative) to degree-N Bernstein on [a/s,b/s].
T = [[1],[0,1]]
while len(T)<=N:
    row = [0]+[2*v for v in T[-1]]
    for i,v in enumerate(T[-2]):
        row[i] -= v
    T.append(row)
L = lcm(*(comb(N,i) for i in range(N+1)))
@cache
def matrix(a,b,s,order):
    assert -s <= a < b <= s
    out = []
    for poly in T:
        for _ in range(order):
            poly = [i*v for i,v in enumerate(poly) if i]
        powers = [sum(poly[d]*comb(d,j)*a**(d-j)*(b-a)**j*s**(N-d)
                      for d in range(j,len(poly))) for j in range(N+1)]
        out.append([sum(powers[j]*comb(i,j)*(L//comb(N,j)) for j in range(i+1))
                    for i in range(N+1)])
    scale = L*s**N
    g = gcd(scale, *(v for row in out for v in row))
    return np.array([[v//g for v in row] for row in out],dtype=object),scale//g

def coefficients(box, diff=()):
    A,scale = C,D
    for j,iv in enumerate(box):
        M,d = matrix(*iv,diff.count(j))
        A = np.tensordot(A,M,axes=([0],[0]))
        scale *= d
    return A,scale

def local(z):
    r = S//8192
    box = tuple((max(-S,centers[k]-r), min(S,centers[k]+r), S) for k in z)
    free = [i for i,k in enumerate(z) if k not in (0,14)]
    face = tuple(N if k==0 else 0 if k==14 else slice(None) for k in z)
    for i,k in enumerate(z):
        if i not in free:
            A,_ = coefficients(box,(i,))
            assert (A.max()<0 if k==0 else A.min()>0), z
    H = {}
    for i,j in combinations_with_replacement(free,2):
        A,d = coefficients(box,(i,j))
        H[i,j] = (A[face],d)
    if free:
        d = lcm(*(m for _,m in H.values()))
        B = {ij:A*(d//m) for ij,(A,m) in H.items()}
        i = free[0]
        a = B[i,i]
        assert a.min()>0,z
        if len(free)>=2:
            j = free[1]
            b,e = B[i,j],B[j,j]
            assert (a*e-b*b).min()>0,z
        if len(free)==3:
            c,f,g = B[0,2],B[1,2],B[2,2]
            assert (a*e*g+2*b*c*f-a*f*f-e*c*c-g*b*b).min()>0,z
    return tuple((a,b) for a,b,_ in box)

reps = sorted({tuple(sorted((min(t,28-t) for t in (x,y,z)),reverse=True))
               for x,y,z in product(range(28),repeat=3)
               if (x or y or z) and (x+y+6*z)%28==0 and (y+z)%4==0})
assert len(reps)==27
regions = set()
for z in reps:
    regions.update(permutations(local(z)))
    print('local OK',z,flush=True)
assert len(regions)==98

# Integer dyadic coordinates on the S-grid. All controls are LOWER bounds
# in units 2^-48. Only these lower bounds use fixed-width integers.
def split(A,j):
    q = np.moveaxis(A,j,0)
    left,right = np.empty_like(q),np.empty_like(q)
    for t in range(N+1):
        left[t],right[N-t] = q[0],q[-1]
        if t<N:
            q = (q[1:]+q[:-1])//2
    return np.moveaxis(left,0,j),np.moveaxis(right,0,j)

stats = Counter()
def visit(B,box,depth,near):
    stats['nodes'] += 1
    stats['depth'] = max(stats['depth'],depth)
    if any(box[i][1]<box[i+1][0] for i in (0,1)):
        stats['order'] += 1
        return
    if B.min()>=0:
        stats['sign'] += 1
        return
    if any(all(l<=a and b<=h for (a,b),(l,h) in zip(box,R)) for R in near):
        stats['local'] += 1
        return
    j = depth%3
    a,b = box[j]
    assert (b-a)%2==0 and b>a, box
    m = (a+b)//2
    stats['splits'] += 1
    for child,iv in zip(split(B,j),((a,m),(m,b))):
        visit(child,box[:j]+(iv,)+box[j+1:],depth+1,near)

for k,j,i in combinations_with_replacement(range(-8,8),3):
    cube = [(t,t+1,8) for t in (i,j,k)]
    A,d = coefficients(cube)
    B = (A*2**48)//d
    assert -(2**61)<B.min() and B.max()<2**61
    box = tuple((a*(S//8),b*(S//8)) for a,b,_ in cube)
    near = [R for R in regions if all(a<=h and l<=b for (a,b),(l,h) in zip(box,R))]
    stats['roots'] += 1
    visit(B.astype(np.int64),box,0,near)
assert stats['roots']==816 and stats['nodes']==816+2*stats['splits']
assert stats['sign']+stats['order']+stats['local']==816+stats['splits']
print('A OK',dict(stats))
