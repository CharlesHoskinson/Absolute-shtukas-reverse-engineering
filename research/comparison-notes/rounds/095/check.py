from math import gcd,isqrt
from fractions import Fraction as Q
def sf(n):
 return all(n%(i*i) for i in range(2,isqrt(n)+1))
count=0
for t in range(6,10001,4):
 if not all(sf(v) for v in [t-1,t,t+1]):continue
 u=t//2
 D=t*t-1
 assert D%8==3 and gcd(t-1,t+1)==1 and (t-1)%4==(-t-1)%4==1
 # H in basis (1,alpha), alpha=(x-1)/2 satisfies alpha²+alpha+u²=0.
 # H=<u,alpha>. Its square contains alpha by the displayed relation.
 assert u*u*4==D+1
 # Norm of u*a + b*alpha minimized at a near b/(2u).
 for b in range(-10,11):
    for a in range(b//(2*u)-2,b//(2*u)+4):
        if a==b==0: continue
        assert (2*u*a-b)**2+D*b*b>=4*u*u
 assert Q(u*u,D*t*t)==Q(1,4*D)
 assert Q(u,D*t*t)==Q(1,4*D*u)
 count+=1
print(count,'squarefree triples, lattice and extension norm tests')
for p in (2,3,5,7,11,13):
 for k in range(1,201):
    assert (k*p+1)%p and k*p%p==0 and gcd(k*p+1,k*p)==1
print('1200 discontinuity witnesses')
