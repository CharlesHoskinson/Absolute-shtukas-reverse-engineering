"""Compare the literal finite theta indexing with the signed formula.
Keys (contact index, root exponent) are formal factors, not Kummer classes.
At index zero only the isolated mark occurs. Positive factors truncated
by index never feed smaller indices under the sign conversion.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb
from itertools import product
from pathlib import Path
import re

def weight(a,b,j):
    return comb(4,j)*(2*a)**(4-j)*(4*b)**j

def indices(M,par,c,j,L):
    # Two tails of g, after shifting Z^c into the fundamental interval.
    out=Counter()
    for a in range(par,2*M,2):
        aa=a*c%(2*M)
        for b in range(M):
            bb=b*c%M
            for l in range(aa,L+1,2*M):
                out[l,bb]+=weight(a,b,j)
            for l in range(2*M-aa,L+1,2*M):
                out[l,-bb%M]+=weight(a,b,j)
    return out

def linear(M,*terms):
    out=Counter()
    for scale,row in terms:
        for t,v in row.items():
            out[t]+=scale*v
    return {t:v%M for t,v in out.items() if v%M}

def sign(M,L,row):
    out=Counter()
    for (a,b),v in row.items():
        if a==b==0: # 1+1 contributes zero here
            assert v%M==0
            continue
        out[a,b]-=v
        if 2*a<=L:out[2*a,2*b%M]+=v
    return out

def trial(M,j,L):
    c=13
    h=pow(2,-4,M)
    s=(c*c-pow(c,-4,M))%M
    out=[]
    for par,eps in [(0,-1),(1,1),(1,-1)]:
        row=linear(M,(c*c,indices(M,par,1,j,L)),(-1,indices(M,par,c,j,L)))
        expected={(l,b):(1 if l==0 else 2)*weight(l,b,j) for l in range(par,L+1,2) for b in range(M)}
        assert row==linear(M,(s,expected))
        out.append(row if eps==1 else sign(M,L,row))
    ev={(l,b):(1 if l==0 else 2)*weight(l,b,j) for l in range(0,L+1,2) for b in range(M) if l or b}
    total=linear(M,*[(1,row) for row in out])
    assert total==linear(M,(s*(h-1),ev))
    assert not linear(M,(1,total),(-s*(h-1),ev))
    if M==5:assert not total
    if M==25 and j==4:
        assert total and all(v%5==0 for v in total.values())
        assert total!=linear(M,(s*(h-1),{t:v for t,v in ev.items() if t[0]}))
    return sum(map(len,out))

for M in [5,25,125]:
    L=4*M+8
    print('M',M,'through',L,'nonzero formal factor counts', [trial(M,j,L) for j in range(5)])
    for j in range(5):
        for a,b in product(range(2*M),range(M)):
            for h in range(5):
                assert (weight(a+2*M*h,b+M*h,j)-weight(a,b,j))%M==0
print('All shift weights preserved. Dropping the isolated constant detected at 25.')
b=-F(4**4,42*2*24*6)
r=F(1,32)-1
alpha,beta=1/(b*(1-r)),1/(b*(1+2*r))
assert (alpha,beta)==(-24,F(252,5))
D0=4*24*(5**6-1)*(13**6-1)
assert D0%5
print('alpha beta D0 mod 5',alpha,beta,D0%5)
for d in [1,2,5]:
    ranks=[]
    for j in range(1,5):
        # Elementary leading depth in the tame degree-20 test field for d=1,2.
        # Boundary cases taken from IR40, not inferred solely from the depth.
        def active(v):
            if v==5 and j in (3,4):return d==5
            if v==4 and j==3:return d!=5
            return 4*v+5*(4-j)<25 and v%5!=0
        ranks.append(int(active(d))+int(active(2*d)))
    assert ranks=={1:[2,2,2,2],2:[1,1,2,2],5:[0,0,1,1]}[d]
    print('conditional ranks at depth',d,ranks)
for a,b in [(96,119),(119,96)]:
    # Formal odd, even coordinates on the d=2 endpoint after division by five.
    pairs=set()
    for x,y in product(range(5),repeat=2):
        pairs.add((int(alpha)*(a-b)*y%5,252*(-3)*pow(16,-1,5)*x%5))
    assert len(pairs)==25
assert 2**4%5==1 and 2**4%25!=1
print('Two orientations, 25 distinct pairs per orientation in triangular coordinates.')
table=Path('rounds/060/Survival.md').read_text()
rows=[tuple(map(int,line.split('|')[2:8])) for line in table.splitlines() if re.match(r'^\| [*01] \|',line)]
assert {(d,l,j) for d,l,v,j,i,m in rows}=={(1,2,1),(1,3,2),(1,4,3),(2,1,1),(2,2,3),(5,1,3),(5,1,4)}
print('Round 60 matches all seven IR40 rows.')
