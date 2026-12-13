"""Check the rectangle and both multiplication orders over F4/F2."""
from itertools import product

# Bit i is the coefficient of t^i modulo t^2+t+1.
def mul(a, b):
    x = (a if b & 1 else 0) ^ (a << 1 if b & 2 else 0)
    return x ^ 7 if x & 4 else x

def times(g, h):
    x,y,z = g
    u,v,w = h
    return x ^ u, y ^ v, z ^ w ^ mul(x,v)

def strip(g):
    x,y,z = g
    return (y < 2 and z < 2) or (x < 2 and z ^ mul(x,y) < 2)

def points(g,a,b,u,v):
    X = a,0,mul(a,v)
    Y = 0,b,mul(u,b)
    p,q = times(g,X),times(g,Y)
    return g,p,q,times(p,Y),times(q,X)

def main():
    F = range(4)
    G = list(product(F,repeat=3))
    for g in G:
        if not strip(g):
            continue
        x,y,_ = g
        for t in F:
            if y < 2:
                assert strip(times(g,(t,0,0)))
            if x < 2:
                assert strip(times(g,(0,t,0)))
        for a,b in product(range(1,4),repeat=2):
            for u,v in product(F,repeat=2):
                good = all(map(strip,points(g,a,b,u,v)))
                assert good == (a < 2 and b < 2 and x ^ u < 2 and y ^ v < 2)
    # Keeping only one order admits an offset outside the base.
    assert list(map(strip,points((0,0,0),1,2,0,0))) == [True]*4+[False]
    # No pair of translations can hide a full central fibre.
    for l,r in product(G,repeat=2):
        assert sum(strip(times(times(l,(0,0,t)),r)) for t in F) <= 2
    print("Both orders force base offsets. A single order fails. Central fibres escape.")

if __name__ == '__main__':
    main()
