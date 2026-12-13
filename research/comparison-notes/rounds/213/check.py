"""Raw quotient checks, including the first digit outside the smoothing depth."""
from functools import cache
from math import gcd,prod

@cache
def factors(n):
    f={}
    for p in range(2,n+1):
        while n%p==0:
            f[p]=f.get(p,0)+1
            n//=p
        if n==1:break
    return f

def step(n):
    return prod(p if p!=2 else 4 if e==4 else 8 for p,e in factors(n).items())

def cubic(l,h,u):
    B=3*u-l-h
    J=3*u*u-2*(l+h)*u+l*h
    return 2*B*J-3*u*(u-l)*(u-h)

def residue(x,y,r,u):
    A=2*r-x-y
    B=(r-x)*(r-y)
    m=2*(r-u)-A
    a2,a4=-2*A,A*A-4*B
    c4=16*(a2*a2-3*a4)
    c6=-64*a2**3+288*a2*a4
    z=c6-(12*m-4*a2)*c4
    t=2*u-x-y
    assert z==192*(t*(4*A*A-3*(x-y)**2)-A*(x-y)**2)
    return z

for H in range(16,401):
    for L in range(1,H):
        R=H-L
        if gcd(L,H)>1 or all(x%16 for x in (L,R,H)): continue
        a,b,c=map(step,(L,R,H))
        M=a*b*c
        v=a*c*(H//c*pow(a,-1,b)%b)
        for u in set(range(v,H,M))|{v-M,v,v+M}:
            assert u%(a*c)==(H-u)%(b*c)==0
            X=cubic(L,H,u)
            assert X%(4*M)==0
            loss=1
            for x,y,r in ((0,L,H),(0,H,L),(L,H,0)):
                z=residue(x,y,r,u)
                b0=2*r-x-y
                t=2*u-x-y
                assert 8*X==z//192+15*t*t*(t-b0)
                for p,e in factors(y-x).items():
                    if p<5:continue
                    cut=p**(4*e)
                    assert gcd(z,cut)==gcd(X,cut)
                    loss*=gcd(z,cut)//p
            if 0<u<H:
                assert X and abs(X)<5*H**3 and X%(4*M*loss)==0

# Raw roots -16,0,7 shifted by 16. The kernel is at the shifted root 0.
# The even gap has valuation four. Transport is integral for this kernel.
L,H=16,23
p=7
G=H-L
b=-L-H
t=b*G**2*pow(4*b*b-3*G**2,-1,p**5)%p**5
u=(t+L+H)*pow(2,-1,p**5)%p**5
u+=p**5*(-u*pow(p**5,-1,8*23)%(8*23))
assert u%184==0 and (H-u)%7==0
z=residue(L,H,0,u)
X=cubic(L,H,u)
assert z%p**5==0 and gcd(X,p**5)==p**4
J=3*u*u-2*(L+H)*u+L*H
assert gcd(J,p**5)==p**2
print('The grid and the three raw quotients agree through smoothing depth.')
print('Depth control at L=16, H=23, u=',u,': J stops at 2, cubic at 4, target reaches 5.')

# The three coordinate axes and their transverse Taylor coefficients.
from fractions import Fraction as F
from itertools import product
from math import comb
def rank(rows):
    a=[list(map(F,row)) for row in rows]
    r=0
    for c in range(len(a[0])):
        pivot=next((k for k in range(r,len(a)) if a[k][c]),None)
        if pivot is None:continue
        a[r],a[pivot]=a[pivot],a[r]
        a[r]=[x/a[r][c] for x in a[r]]
        for k in range(r+1,len(a)):
            a[k]=[x-a[k][c]*y for x,y in zip(a[k],a[r])]
        r+=1
    return r

def coeff(v,k,n):
    poly=[F(1),F(0),F(0)]
    for i,e in enumerate(v):
        for _ in range(e):
            if i==k:continue
            s=F(1,2) if i==(k+1)%3 else -F(1,2)
            poly=[0,poly[0]*s,poly[1]*s-poly[0]/16]
    return poly[n]
for d in range(4):
    V=[v for v in product(range(d+1),repeat=3) if sum(v)==d]
    A=[[coeff(v,k,n) for v in V] for k in range(3) for n in range(3)]
    assert len(V)-rank(A)==int(d==3)
    if d==3:
        X=[3 if max(v)==1 else 2 if max(v)==2 else 0 for v in V]
        assert all(sum(x*y for x,y in zip(row,X))==0 for row in A)
print('Rational Taylor systems have trivial kernel below degree three and only the cubic at degree three.')
