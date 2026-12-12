from math import gcd,isqrt
from fractions import Fraction as Q
def sf(t):
 return all(t%(p*p) for p in range(2,isqrt(t)+1))
def gauss(x,y,z):
 # norm x*a^2+y*a*c+z*c^2, unimodular translations and swaps
 while True:
    if x>z:x,z=z,x
    if abs(y)<=x:return x
    m=(y+x)//(2*x)
    y,z=y-2*m*x,z-m*y+m*m*x
tests=cases=bad=0
for n in range(1,11):
 for p in (3,5,7,11,13,17,19,23,29,31):
    T=p**n
    if T>10**8:continue
    for b in range(1,min(T+1,200),2):
        if b%p==0 or not (sf(2*T-b) and sf(2*T+b)):continue
        A=4*T*T-b*b
        assert A%8==3 and gcd(A,b)==1 and gcd(2*T-b,2*T+b)==1
        cases+=1
        values=[]
        for k in range(1,2*n+1):
            # alpha^2 = -b alpha -T^2. Relative to (1,alpha),
            # the product of prior basis (p^(k-1),alpha) with (p,alpha)
            # has generators (p^k,0),(0,p^(k-1)),(0,p),(-T^2,-b).
            # All lie in claimed lattice. Index by gcd of minors.
            q=p**k
            assert T*T%q==0
            a=[(q,0),(0,q//p),(0,p),(-T*T,-b)]
            assert gcd(*(u*y-v*x for u,v in a for x,y in a))==q
            minimum=gauss(q*q,-b*q,T*T)
            assert minimum==min(q*q,T*T)
            exponent=min(2*k,2*n)-k
            assert minimum==p**exponent*q
            values.append(Q(exponent,2*k))
            assert min(values)==(Q(1,2) if k<=n else Q(2*n-k,2*k))
            if k>n and minimum!=q*q:bad+=1
            tests+=1
        assert values[-1]==0 and all(v>0 for v in values[:-1])
        if b>21:break
assert gauss(100,-190,100)<100 # removing the balance hypothesis breaks the minimum
print(cases,'fields/parameters,',tests,'ideal products, minima and running budgets,',bad,'failures of extrapolating the first branch')
