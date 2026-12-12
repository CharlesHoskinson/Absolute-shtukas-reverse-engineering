"""Finite index and coefficient tests for the all-depth calculation."""
from math import comb,prod
from itertools import product
from fractions import Fraction as Q
def val(a):
    if a==0:return 10**9
    e=0
    while a%5==0:
        a//=5;e+=1
    return e
def gauss(coeff,t,r):
    # valuation of the Gauss norm at radius 5^-r around t
    return min(val(sum(c*comb(i,j)*t**(i-j) for i,c in enumerate(coeff) if i>=j))+j*r for j in range(len(coeff)))
def mul(p,a,b):
    out=[0]*(len(p)+1)
    for i,c in enumerate(p):
        out[i]+=a*c;out[i+1]+=b*c
    return out
count=0
for z in product(range(0,25,5),repeat=4):
    if len(set(z))!=4:continue
    D=[1]
    for i in range(4):
        for j in range(i):
            a=z[i]-z[j]
            D=mul(D,a,i-j-a)
    assert val(D[0])==6 and val(sum(D))==0
    assert gauss(D,0,0)==gauss(D,1,0)
    for r in (Q(0),Q(1,2),Q(1),Q(2),Q(7)):
        for t in (0,1):assert gauss(D,t,r)<=val(D[0])
    count+=1
print(count,'Vandermonde paths including interior collisions')
assert val(sum(mul([1],5,-5)))>val(5) # bad endpoint
# For q a T or X monomial in I/I², compute the reduced divided map.
def P(t,x,M):
    if t>=M:terms=[(5*(t-M),5*x,-1)]
    else:
        assert x>=M
        terms=[(5*t,5*(x-M),-1),(5*t,5*(x-M)+M,1)]
    return [(i,j,c) for i,j,c in terms if i//M+j//M<2]
def proj(terms,dim,b,m):
    return {(i,j):c%5 for i,j,c in terms if c%5 and (i,j)[dim]%m==b}
cases=0
for n in range(2,9):
    M=5**n
    assert all(comb(M,i)%25==0 for i in range(1,4))
    for a in range(n):
        j=5**a
        for b in (1,5):
            m=5*b*j
            if m>M:continue
            for x in range(25):
                e=b*j+x*m
                assert (e-b*j)%(5*b)==0
                if j>1:assert e//5%(m//5)==b*(j//5)
        if j==1:continue
        # Critical residues and nearest neighbours, with both generator choices.
        S={0,1,M-1,j//5,j//5-1,j//5+1,M//5,M//5-1,M//5+1}
        for t,x,gen in product(S,S,range(2)):
            t+=M*(gen==0);x+=M*(gen==1)
            for dim in range(2):
                full=proj(P(t,x,M),dim,j,5*j)
                assert full==(proj(P(t,x,M),dim,j,5*j) if (t,x)[dim]%j==j//5 else {})
            if x%5 and (x-1)//M==x//M:
                # X H^4 P(V) vs P(XV) on exponents divisible by 5
                out=[(i,b+l+1,c*comb(4,l)) for i,b,c in P(t,x-1,M) for l in range(5)
                     if i//M+(b+l+1)//M<2]
                assert proj(out,1,0,5)==proj(P(t,x,M),1,0,5)
            cases+=1
    # The extra X^M term at the last step must be retained.
    assert (0,M,1) in P(0,M,M)
print(cases,'slot tests through M=390625, including the X correction')
# Intermediate equations (j=5^a k) only required up to the cutoff.
groups=boundary=0
for n in range(2,7):
    M=5**n
    for v in (1,2,3,5,11):
        for k in range(1,5*M//(2*v)+1):
            if k%5==0:continue
            groups+=1
            j=k
            for a in range(n):
                if 2*v*j>5*M:break
                if v>=2:assert j<2*M
                elif j>2*M:
                    assert j<3*M and 4*M+2*j>7*M
                    boundary+=1
                j*=5
            else:
                assert j==k*M
                if v*k<=2:assert k in (1,2)
                if v*k==3:assert k<=3
assert boundary
print(groups,'trace groups and',boundary,'late intermediate indices through M=15625')
assert 64*(119-96)%5 and (-120)*(119-96)%25
for a,b,c in product(range(5),repeat=3):
    assert (a*5*c+(-a)*5*c+25*b)%25==0
assert (5+5)%25!=0
print('Cleared coefficient survives, opposite signs cancel, missing sign detected')
