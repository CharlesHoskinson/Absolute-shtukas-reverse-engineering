from fractions import Fraction as Q
from math import gcd
from itertools import combinations,product
from collections import defaultdict
def factor(n):
    p=2
    while p*p<=n:
        v=0
        while n%p==0:n//=p;v+=1
        if v:yield p,v
        p+=1
    if n>1:yield n,1
def block(n,k):
    x=y=1
    for p,e in factor(n):
        if e%k==0:x*=p**(e//k)
        else:y*=p**e
    return x,y
rows=defaultdict(list)
for a in range(1,151):
 for b in range(1,81):
    if gcd(a,b)>1:continue
    for k in (2,3,5):
        x,y=block(a,k)
        rows[k,b,y].append((a,x))
n=0
for (k,b,y),pts in rows.items():
 for (a,x),(ap,xp) in combinations(pts,2):
    w=Q(a+b,ap+b)
    u=Q(x,xp)
    D=abs(a-ap)
    T=abs(x-xp)
    assert D%(T*y)==0
    z=1/(u-1)
    assert abs((z+1)**k-z**k)==Q(D,y*T**k)
    assert (w-1)/(u**k-w)==Q(ap,b)
    n+=1
print(n,'projective pair recoveries including negative z')
# K=Q(sqrt(-5)), b=1+sqrt(-5), t=4n^3/b. T=(n-m)G is nonprincipal.
ns=[n for n in range(1,301) if gcd(n,30)==1 and all(n%(j*j) for j in range(2,18))]
def div(x,y):
    a,b=x;c,d=y
    N=c*c+5*d*d
    return Q(a*c+5*b*d,N),Q(b*c-a*d,N)
for n,m in combinations(ns,2):
    u=Q(n,m)
    z=1/(u-1)
    normD=Q((4*(n**3-m**3))**2,2)
    normT=2*(n-m)**2
    assert normD/normT**3==((z+1)**3-z**3)**2
    a,b=div((4*n**3+1,1),(4*m**3+1,1))
    assert div((a-1,b),(u**3-a,-b))==div((4*m**3,0),(1,1))
print(len(ns)*(len(ns)-1)//2,'nonprincipal norm and recovery identities')
assert not any(a*a+5*b*b==2 for a,b in product(range(-2,3),repeat=2))
# Check the finite elimination with artificial scalar parameters; no evidence of triples.
hits=[0,0,0]
for h in range(1,16):
 for R in range(h+1):
  for q in range(1,2*R//3+1):
   P=2*R-3*q
   for A in range(min(R,3*P)+1):
    for B in range(min(R-A,3*P)+1):
     cubes=[B//3,(B+1)//3,(B+2)//3]
     C=min(3*P-A,R-A-B)
     t=min(R,(3*h-R+3*A+2*B+C)//4)
     if t<A+B+C:continue
     z=0
     for i,b in enumerate(cubes+[0]):
        if q<=R-h+A+2*z:
            if i==0:assert 10*q<=7*R-h
            else:assert 45*q<=h+27*R
            hits[int(i>0)]+=1
            break
        if q>t-A-z:break
        if i==3:
            hits[2]+=1
            assert 13*q<=3*h+5*R
        z+=b
assert min(hits)>0
print(hits,'square, cube-crossing and no-crossing branches')
assert Q(28,45)<Q(68,105)<Q(46,71)
