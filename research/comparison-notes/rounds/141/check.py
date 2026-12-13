"""Verify sharp examples in rational quotient rings, using modular rank witnesses."""
from math import isqrt

P = 1009
assert all(P % j for j in range(2, isqrt(P)+1))

def powers_rank(n, terms, relation):
    # T**n = sum(c*T**j for j,c in relation). Sparse multiplication
    # by the proposed central difference, then elimination modulo P.
    v = [1] + [0]*(n-1)
    pivots = {}
    for _ in range(n):
        row = v[:]
        for i in range(n):
            if row[i] == 0:
                continue
            if i not in pivots:
                inv = pow(row[i], -1, P)
                pivots[i] = [(x*inv) % P for x in row]
                break
            row = [(x-row[i]*y) % P for x,y in zip(row,pivots[i])]
        else:
            break
        out = [0]*(n+max(i for i,_ in terms))
        for i,c in terms:
            for j,a in enumerate(v):
                out[i+j] += c*a
        for i in range(len(out)-1,n-1,-1):
            for j,c in relation:
                out[i-n+j] += c*out[i]
        v = [x % P for x in out[:n]]
    return len(pivots)

def deriv(poly):
    return {i-1:i*c for i,c in poly.items() if i and c}

def prod(f,g):
    h = {}
    for i,a in f.items():
        for j,b in g.items():
            h[i+j] = h.get(i+j,0) + a*b
    return {i:c for i,c in h.items() if c}

def horizontal(x,y,z):
    return deriv(z) == prod(x,deriv(y))

for m in range(2,11):
    n = m*m
    assert horizontal({1:2*(m+1)}, {m:1}, {m+1:2*m})
    assert horizontal({m:m+1,0:-2*(m+1)}, {1:1}, {m+1:1,1:-2*(m+1)})
    assert not horizontal({1:2*(m+1)}, {m:1}, {m+1:2*m,1:1})
    assert powers_rank(n, [(m+1,2*(m-1)),(m,2*m)], [(1,2),(0,2)]) == n
    assert powers_rank(m, [(1,-2*m)], [(0,2)]) == m
    # A base-field value cannot witness the claimed extension.
    assert powers_rank(n, [(0,1)], [(1,2),(0,2)]) == 1

print('Both sharp families have full power rank in the tested degrees. Controls distinguished.')
