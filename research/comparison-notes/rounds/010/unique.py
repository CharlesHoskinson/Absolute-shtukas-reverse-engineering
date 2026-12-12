"""Deterministic Lucas primality certificates for the j=4 grid."""
if not __debug__:
    raise RuntimeError("Certificate checks require assertions")
from math import prod,isqrt,gcd
from fractions import Fraction as F

large=[143017170904103,1782876198347438340407,128618164135073197222673453203]
aux=[241781,378691,2503,17681,2003,4007,47111,376889,81550488043,55633,
     1913,9105881,2417,1013,6079,1549,6197,21157610120611729,385317360005372102956499]
primes={p for p in range(2,1000) if all(p%a for a in range(2,isqrt(p)+1))}
for p in sorted(aux+large):
    z=p-1
    divisors=[]
    for r in sorted(primes):
        if z%r==0:
            divisors.append(r)
            while z%r==0:z//=r
    assert z==1
    a=next(a for a in range(2,1000) if pow(a,p-1,p)==1 and
           all(gcd(pow(a,(p-1)//r,p)-1,p)==1 for r in divisors))
    print(p,'generator',a)
    primes.add(p)
H=2**237
L=3**91
R=H-L
assert R==5**6*431*prod(large) and {5,431,*large}<=primes
d=5*431*prod(large)
u=L+9*(R//625)
assert u%24==(H-u)%(8*d)==0
# Independent elementary bound for log(16H/L).
def logs(k):
    x=F(k-1,k+1)
    y=sum(2*x**i/i for i in range(1,101,2))
    return y,y+2*x**101/(101*(1-x*x))
a,b=logs(2)
c,e=logs(3)
lo,hi=241*a-91*e,241*b-91*c
t=F(L,H)
y=F(u,H)
lower=1-y*hi/(1-t)**2
upper=1-(y-t)*lo
assert lower*upper>0 and lower<=upper
s0=F(34123567655,10**12)
s1=F(34123567656,10**12)
assert s0<=min(abs(lower),abs(upper))<=max(abs(lower),abs(upper))<=s1
spacing=F(24*d,H)*lo
assert spacing>F(51,100)>2*s1
print('spacing > 0.51; unique minimum in [0.034123567655,0.034123567656]')
