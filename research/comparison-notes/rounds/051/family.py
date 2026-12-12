"""Interval checks for the constant 3/11 shadow without materializing H."""
from flint import arb,acb,ctx
from math import isqrt,gcd
ctx.prec=384
lg2=arb(2).log();lg3=arb(3).log()
alpha=lg2/lg3
def K(t):return acb(t).elliptic_k().real
def value(s):
 t=1/(1+s.exp())
 w=arb.pi()/(4*K(t)*K(1-t))
 f=1-acb(t).elliptic_e().real/K(t)+w
 return (f-arb(3)/11)/w
def floor(x):return int(x.floor().unique_fmpz())
lo,hi=arb(0),arb(12)
assert value(lo)>0 and value(hi)<0
for j in range(180):
 v=(hi+lo)/2
 if value(v)>0:lo=v
 else:
    assert value(v)<0
    hi=v
xi=lo.union(hi)
def cf():
 v=alpha;u,p,l,q=0,1,1,0
 while True:
    a=floor(v);v=1/(v-a)
    u,p=p,u+a*p;l,q=q,l+a*q
    assert gcd(p,q)==1 and abs(q*alpha-p)*q<1
    yield p,q
last=0
for p,q in cf():
 if q<10**5:continue
 k=1
 while k*11<=isqrt(q):k*=11
 if k==last:continue
 last=k
 target=xi/(10*k*lg3)-alpha/2
 j=floor(q*(target-q*alpha)+arb(9)/2)
 m=q+(j*pow(p,-1,q))%q
 n=floor(m*alpha-target+arb(1)/2)
 assert q<=m<2*q and n>0
 a,b=5*k*(2*m+1),10*k*n
 assert b%2==0 and a>4
 assert (pow(2,a,11*k)+pow(3,b,11*k))%(11*k)==0
 s=a*lg2-b*lg3
 assert 2<(s-xi)*q/(10*k*lg3)<6
 y=-value(s)
 assert 0<y<1
 print('q',q,'k',k,'a',a,'b',b,'N/H <= 6/',k,'size times q/k in',floor(y*q/k),floor(y*q/k)+1)
 if k>=11**6:break
# At depth one the putative numerator is not zero at the node of H.
assert (2**5+3**10)%11==0 and (2**5+3**10)%121!=0
print('depth-one control excluded')
