"""Exact finite grids via integer generating functions for one row and slack."""
from math import comb
from fractions import Fraction as F
def stats(n,m,p,T,R):
    D=T*p**m
    B=R*D
    a=[[0,0,0] for _ in range(B+1)]
    a[0][0]=1
    for i in range(n):
        for j in range(1,m+1):
            w=p**j if i==0 else 0
            c=j*p**j
            for k in range(c,B+1):
                t,u,v=a[k-c]
                a[k][0]+=t
                a[k][1]+=u+w*t
                a[k][2]+=v+2*w*u+w*w*t
    count,b,s=map(sum,zip(*a))
    return count,F(b,count*D),F(s,count*D*D)
cases=0
for n in [1,2,3]:
 for m in [1,2,3]:
  for p in [2,3,5,7]:
   for T in [1,3,12,48]:
    R=2
    c,b,s=stats(n,m,p,T,R)
    if m==1:assert c==comb(R*T+n,n) and b==F(R,n+1)
    q=n*m
    H=sum(F(1,i) for i in range(1,m+1))
    H2=sum(F(1,i*i) for i in range(1,m+1))
    nu=R*H/(q+1)
    var=R**2*(H2-H**2/(q+1))/((q+1)*(q+2))
    # Integrate the square on the enlarged simplex exactly.
    delta=F(2*q,R*T)
    integral=(1+delta)**q*((1+delta)**2*var+(delta*nu)**2)
    moment=s-2*b*nu+nu**2
    # sqrt(moment) <= sqrt(integral) + 2/T
    e=F(2,T)
    gap=moment-integral-e**2
    assert gap<=0 or gap**2<=4*e**2*integral
    cases+=1
assert stats(1,1,2,1,2)[2]-1>F(1,3)
print(cases,'exact grid second moments checked, missing mesh correction detected')
