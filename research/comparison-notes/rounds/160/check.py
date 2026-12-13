"""Check the fixed-row cover and the rational Hilbert-symbol table of Mixed.md."""
from itertools import product
from math import comb, prod
import numpy as np

S = (2,3,5,7,17,43)
lam, mu = 1290, 25585

def obstruction(x):
    return (int(x<0) + int(x%7==0))%2

def hilbert(a,b,p):
    # Squarefree inputs. Return one for the nontrivial symbol.
    i,j = int(a%p==0),int(b%p==0)
    a,b = a//p**i,b//p**j
    if p==2:
        return ((a-1)*(b-1)//4+i*((b*b-1)//8)+j*((a*a-1)//8))%2
    return ((p-1)//2*i*j+j*int(pow(a,(p-1)//2,p)!=1)
            +i*int(pow(b,(p-1)//2,p)!=1))%2

def candidates(fields):
    def compatible(a,b):
        return (a>0 or b>0) and not any(hilbert(a,b,p) for p in S)
    classes = (prod(q**e for q,e in zip((-1,)+S,bits))
               for bits in product((0,1),repeat=7))
    return {x for x in classes if all(compatible(x,f) for f in fields)}

def matrix(a,b,c,d):
    # Column j expands (a+cX)^(4-j)(b+dX)^j.
    def entry(i,j):
        v = sum(comb(4-j,k)*a**(4-j-k)*c**k*comb(j,i-k)*b**(j-i+k)*d**(i-k)
                for k in range(5-j) if 0<=i-k<=j)
        return ((a*d-b*c)*v-int(i==j))%16
    return [[entry(i,j) for j in range(5)] for i in range(5)]

def check():
    group = list(product(range(1,16,2),range(0,16,2),range(0,16,2),range(1,16,4)))
    a,b,c,d = np.array(group,dtype=np.int64).T
    det = a*d-b*c
    A,B,C,E = c//2%2,b//2%2,(det-1)//2%2,(det**2-1)//8%2
    j = ((d-1)//4+E)%2
    cases = [
        ((lam,mu), (A==0)&(B==0), {1,15,-1190,-714}),
        ((-1,), C==0, {1,2,5,10,17,34,85,170}),
        ((-lam,), A==C, {1,10,129,1290}),
        ((lam,2), (A==0)&(E==0), {1,-119}),
    ]
    masks = [(lam,2,78),(mu,43,95),(-1,7,16),(-lam,7,16),
             (lam,43,31),(2,43,64),(-mu,3,4),(-mu,17,28)]
    for field,p,mask in masks:
        assert sum(hilbert(q,field,p)<<i for i,q in enumerate((-1,)+S)) == mask
    for fields,_,values in cases:
        assert candidates(fields)==values and not any(map(obstruction,values))
    assert candidates((lam,-mu))=={1,mu}
    assert obstruction(mu)==1 and mu%5==0
    covers = [mask for _,mask,_ in cases]
    for sign in (0,1):
        covers.append((A==0)&(B==C)&(c//4%2==sign*C)&(j==sign*C))
    M = np.array([matrix(*g) for g in group],dtype=np.int64)
    assert (M%2==0).all()
    flat = M.transpose(1,0,2).reshape(5,-1)
    used = set()
    for slot in (1,3):
        rows = np.array([(x,1 if slot==1 else w,y,1 if slot==3 else w,z)
                         for x,y,z,w in product(range(8),range(8),range(8),range(0,8,2))])
        for batch in np.array_split(rows,32):
            fixed = ((batch@flat).reshape(len(batch),len(group),5)%16==0).all(axis=2)
            for row,mask in zip(batch,fixed):
                assert mask[0]
                matches = {i for i,H in enumerate(covers) if H[mask].all()}
                assert matches, row
                used.add(min(matches))
    assert used == set(range(6))
    print('Fixed rows covered. Rational norm classes and the target parity checked.')

if __name__=='__main__':
    check()
