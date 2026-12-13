"""Test counter reuse in rational arithmetic. Run from this file's directory or the notes root."""
from fractions import Fraction as Q
from itertools import product
from math import comb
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

def window(a, rows, cols):
    return [[a[i][j] for j in cols] for i in rows]

def model(nu,t):
    n = 2*nu
    phi = [[Q(comb(j,h)*w**j) for j in range(n)] for w in [1,-1] for h in range(nu)]
    inv = inverse(phi)
    for a in (0,1):
        jets = range(a*nu,(a+1)*nu)
        for end in (range(nu),range(n-nu,n)):
            for mat in (window(inv,end,jets),window(phi,jets,end)):
                assert all(x.denominator == 1 for r in inverse(mat) for x in r)
    if nu == 2:
        # A cardinal polynomial for node 1 does not have affine coefficients.
        f = [r[0] for r in inv]
        assert f[0]-2*f[1]+f[2] != 0
    forward = mul(mul(phi,diagonal([t**j for j in range(n)])),inv)
    backward = inverse(forward)
    w = mul(mul(forward,diagonal([1]*nu+[2]*nu)),backward)
    cross = window(w,range(nu),range(nu,n))
    assert any(any(row) for row in cross) == (t**2 != 1)
    if t**2 != 1:
        for a in (0,1):
            for b in (0,1):
                inverse(window(forward,range(a*nu,(a+1)*nu),range(b*nu,(b+1)*nu)))
    return forward,backward

def absolute_test():
    # Two nodes and three states per counter. Compare the complete matrix
    # to the ordered-pair formula, with the actual inverse on the same space.
    f,g = model(1,Q(2))
    C = list(product(range(3),repeat=2))
    labels = [(c,k) for c in C for k in range(2)]
    def shift(c,k,sign):
        return tuple((x+sign*(i==k))%3 for i,x in enumerate(c))
    def repeated(m):
        return [[m[i][j] if c==d else Q(0) for d,j in labels] for c,i in labels]
    p = [[Q(i==j and c==shift(d,j,-1)) for d,j in labels] for c,i in labels]
    t = mul(mul(repeated(g),p),repeated(f))
    ti = inverse(t)
    for mode in ('node','counter','sum'):
        def value(c,i):
            return 1+{'node':i,'counter':c[0],'sum':sum(c)%3}[mode]
        result = mul(mul(ti,diagonal([value(*a) for a in labels])),t)
        changed = any(result[i][j] for i,(c,_) in enumerate(labels)
                      for j,(d,_) in enumerate(labels) if c!=d)
        assert changed == (mode=='node')
        if mode=='sum':
            assert result == diagonal([1+(sum(c)-1)%3 for c,_ in labels])
        elif mode=='counter':
            assert any(result[i][j] for i in range(len(labels)) for j in range(len(labels)) if i!=j)
        for c in C:
            for a,b in [(0,1),(1,0)]:
                mid = shift(c,a,-1)
                dest = shift(mid,b,1)
                w = mul(mul(f,diagonal([value(mid,k) for k in range(2)])),g)
                for i,j in product(range(2),repeat=2):
                    entry = result[labels.index((dest,i))][labels.index((c,j))]
                    assert entry == g[i][b]*w[b][a]*f[a][j]

for nu in range(1,6):
    for theta in [Q(1), Q(-1), Q(2), Q(3,5)]:
        model(nu,theta)
absolute_test()
assert (1-0)%2 == (0-1)%2  # opposite jumps coincide in a binary counter
print('Endpoint inverses, isolated jumps, counter dependence and exact cancellation checked.')
