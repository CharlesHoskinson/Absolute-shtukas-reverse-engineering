"""Finite-field illustrations using ordinary univariate jets of order one."""
from itertools import product

def rank(matrix, p):
    basis = {}
    for row in matrix:
        z = [x % p for x in row]
        for i in range(len(z)):
            if not z[i]:
                continue
            if i in basis:
                z = [(x-z[i]*y) % p for x,y in zip(z,basis[i])]
            else:
                basis[i] = [x*pow(z[i],-1,p) % p for x in z]
                break
    return len(basis)

def jet(t,n):
    # Columns are evaluation minus t times derivative, then derivative.
    # The first two rows are the common identity section.
    return [[1,0]] + [[(1-k)*t**k,k*t**(k-1)] for k in range(1,n)]

def discrepancy(R,x,y,n):
    return [[a*(jet(t,n)[k][h]-jet(u,n)[k][h])
             for a,t in zip(row,x) for h in range(2)]
            for row,u in zip(R,y) for k in range(n)]

def sparse():
    p = 5
    assert rank([sum((jet(t,6)[k] for t in range(3)),[]) for k in range(6)],p) == 6
    for a,b,c,d in product(range(p),repeat=4):
        R = [[a,b],[c,d]]
        if rank(R,p) != 2:
            continue
        for x,y in [([0,1],[1,2]),([0,0],[0,2]),([0,1],[2,2])]:
            B = [[v if t != u else 0 for v,t in zip(row,x)] for row,u in zip(R,y)]
            loss = rank(discrepancy(R,x,y,6),p)
            assert 2*rank(B,p) <= loss
            assert loss >= 2*(2-sum(min(x.count(i),y.count(i)) for i in set(x)))
    # With only three tests a pair of two-dimensional jet spaces intersects.
    assert rank(discrepancy([[1]],[0],[1],3),p) == 1

def pivots():
    for p in [2,3,5]:
        x = list(range(p))
        mats = [[[int(k == (j+i)%p) for k in x] for j in x] for i in x]
        for r in range(2,p+1):
            stack = [row for i,R in enumerate(mats[:r])
                     for row in discrepancy(R,x,[(j+i)%p for j in x],2*r)]
            assert rank(stack,p) == 0
            for c in product(range(p),repeat=r):
                if not any(c):
                    continue
                S = [[sum(a*R[j][k] for a,R in zip(c,mats)) for k in x] for j in x]
                assert r*rank(S,p) >= p
                if r == p and all(a == 1 for a in c):
                    assert rank(S,p) == 1
        # Repeating one translated label allows total cancellation.
        assert rank([[a-b for a,b in zip(row,row)] for row in mats[1]],p) == 0

if __name__ == '__main__':
    sparse()
    pivots()
    print('Verified sparse bound, equal-base matching, pivot equality and failures without separation.')
