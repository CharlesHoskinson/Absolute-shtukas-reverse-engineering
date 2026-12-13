"""Exact Hermite block calculations for the isolated counter transition."""
from math import comb
from fractions import Fraction as Q

def eye(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]

def inverse(a):
    n = len(a)
    rows = [r + s for r,s in zip(a,eye(n))]
    for i in range(n):
        k = next(k for k in range(i,n) if rows[k][i])
        rows[i],rows[k] = rows[k],rows[i]
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for j in range(n):
            if j != i:
                rows[j] = [x-rows[j][i]*y for x,y in zip(rows[j], rows[i])]
    assert [r[:n] for r in rows] == eye(n)
    return [r[n:] for r in rows]

def mul(a,b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]

def diagonal(v):
    return [[x*d for x in r] for d,r in zip(v,eye(len(v)))]

def test(nu,t):
    nodes = [1,-1]
    n = len(nodes)*nu
    phi = [[Q(comb(j,h)*w**j) for j in range(n)] for w in nodes for h in range(nu)]
    inv = inverse(phi)
    def sample(d):
        return mul(mul(phi,diagonal(d)),inv)
    forward = sample([t**i for i in range(n)])
    backward = sample([t**i for i in reversed(range(n))])
    # Distinct counters isolate different node groups even with cyclic wrap.
    for c in range(3):
        for d in range(3):
            targets = [((c-1)%3,d),(c,(d-1)%3)]
            assert len(set(targets)) == 2
    block = mul(mul(backward,diagonal([1]*nu+[0]*nu)),forward)
    b = mul(mul(inv,block),phi)
    q = Q(1,2)
    for k in range(1,nu):
        q *= (Q(1,2)-k)/k
    assert b[-1][0] == q != 0
    assert b[0][-1] == q*t**(2*n-2)
    # If all counters advance together the two factors cancel projectively.
    assert mul(backward,forward) == diagonal([t**(n-1)]*n)

for nu in range(1,7):
    for t in [Q(2), Q(-3,5), Q(1)]:
        test(nu,t)

# Check the extremal inverse coefficient for general M by independent CRT.
# Mod X^M - 1, e = (1+...+X^(M-1))/M. Lift to a jet projector.
def crt(M,nu):
    n = M*nu
    f = [Q(1)]
    for _ in range(nu):
        f = [sum(f[max(i-M+1,0):i+1]) for i in range(len(f)+M-1)]
    jets = [sum(c*comb(i,h) for i,c in enumerate(f)) for h in range(nu)]
    reciprocal = [1/jets[0]]
    for h in range(1,nu):
        reciprocal.append(-sum(reciprocal[h-j]*jets[j] for j in range(1,h+1))/jets[0])
    q = Q(1,M)
    for j in range(1,nu):
        q *= (Q(1,M)-j)/j
    assert len(f)+nu-2 == n-1
    assert f[-1]*reciprocal[-1] == q != 0

for M in [2,3,4,7,8,16]:
    for nu in range(1,9):
        crt(M,nu)
print('Isolated node, extremal coefficient and power ratio verified. Synchronized counter cancels.')

# Grouped permutation fibres over a splitting field modulo 97.
def subset_test(M,nu):
    p = 97
    w = pow(5,96//M,p)
    roots = [pow(w,i,p) for i in range(M)]
    assert len(set(roots)) == M
    n = M*nu
    phi = [[comb(j,h)*pow(x,j,p) % p for j in range(n)]
           for x in roots for h in range(nu)]
    rows = [r+[int(v) for v in e] for r,e in zip(phi,eye(n))]
    for i in range(n):
        k = next(k for k in range(i,n) if rows[k][i])
        rows[k],rows[i] = rows[i],rows[k]
        inv = pow(rows[i][i],-1,p)
        rows[i] = [x*inv%p for x in rows[i]]
        for j in range(n):
            if j != i:
                rows[j] = [(x-rows[j][i]*y)%p for x,y in zip(rows[j],rows[i])]
    assert [r[:n] for r in rows] == eye(n)
    for mask in range(1,(1<<M)-1):
        indices = [i for i in range(n) if mask & (1<<(i//nu))]
        def entry(i,j):
            return sum(rows[i][n+k]*phi[k][j] for k in indices)%p
        # Nonzero Fourier modes can vanish asymmetrically modulo a split prime.
        for b in range(1,M):
            j = n-M+b
            l = n-b
            t = 5
            low = entry(j,0)*entry(l,0)
            high = entry(n-1-j,n-1)*entry(n-1-l,n-1)
            assert (low-high)%p == 0
            assert (high*pow(t,2*(n-1)+j+l,p)
                    - low*pow(t,2*(n-1)-j-l,p)*pow(t,2*(2*n-M),p))%p == 0
        if mask == sum(1<<i for i in range(0,M,2)) and M >= 4:
            assert entry(n-1,0)==0 and entry(n-M//2,0)!=0

for M in [2,4,8]:
    for nu in [1,2,3]:
        subset_test(M,nu)
print('Paired products verified for grouped counters, including vanishing top mode.')
