"""One irreducible quadratic with different local roots and nonunit leading term."""
from fractions import Fraction as F
from itertools import permutations
from math import prod,gcd
def resultant(f,g):
    # Coefficients descending
    rows=[]
    for h,n in [(f,len(g)-1),(g,len(f)-1)]:
        for k in range(n):rows.append([0]*k+h+[0]*(n-1-k))
    m=len(rows)
    return sum((-1)**sum(t[i]>t[j] for i in range(m) for j in range(i+1,m))
               *prod(row[k] for row,k in zip(rows,t)) for t in permutations(range(m)))
def val(x,p):
    assert x
    i=0
    while x%p==0:x//=p;i+=1
    return i
L,R,H=5,176,181
a=5*11*181
Z=H+L
C=H**2-H*L+L**2
D=(H+L)*(2*H-L)*(H-2*L)//2
pol=[-135,135*Z,9*C-45*Z*Z,5*Z**3-3*Z*C-2*D]
def poly(x):return sum(c*x**(3-i) for i,c in enumerate(pol))
y=[F(0)]
for i in range(1,24):
    y.append((int(i==1)+2*(i-2)*y[-1]+sum(y[k]*y[i-k] for k in range(1,i)))/(2*i))
assert y[1:4]==[F(1,2),F(1,16),F(1,32)]
assert all(t.denominator&(t.denominator-1)==0 for t in y)
for depth in (6,9,15,24):
    c=0
    modulus=1
    for p,n,m,reflect in [(5,L,H,False),(11,R,H,True),(181,H,L,False)]:
        M=p**depth
        x=n*pow(m,-1,M)%M
        u=m*sum(t.numerator*pow(t.denominator,-1,M)*pow(x,i,M)
                for i,t in enumerate(y[:depth]))%M
        if reflect:u=(H-u)%M
        assert val(poly(u),p)==4+(p==5)
        c+=modulus*(((-a*u*u-u-c)*pow(modulus,-1,M))%M)
        modulus*=M
    assert c>0 and 1-4*a*c<0
    # Primitive G. One simple integral root per prime, other root has valuation -1.
    I=resultant([a,1,c],pol)
    for p in (5,11,181):
        u=0
        for j in range(1,depth+1):
            u=(-c-a*u*u)%p**j
        assert (a*u*u+u+c)%p**depth==0
        assert val(poly(u),p)==4+(p==5)
        assert val(I,p)>=4+(p==5)
    assert I%(a**4*5)==0
    print('depth',depth,'c',c,'resultant valuations',[val(I,p) for p in (5,11,181)])
print('nonmonic checks complete')
