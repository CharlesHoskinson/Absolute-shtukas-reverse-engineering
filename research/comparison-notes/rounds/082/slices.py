from pathlib import Path
from fractions import Fraction as F
from check import direct
n=0
for e in range(2,21):
 for u in (0,1,[1,1,1][:e]):
  for k in range(1,7):
   ranks=list(direct(2,e,u,k-1))
   out=[F(v,2**(k-1)) for v in ranks]+[F(ranks[-1],2**(k-1))+a for a in range(1,e+1)]
   for l in range(1,2*e+1):
    for c in range(l):
     t=out[l]-out[c]
     assert (t==0)==(2**k*l<=e)
     x=min(l,e)
     r=min(x,max(e//2**k,c))
     num=x*(x+1)-r*(r+1)
     above=max(0,l-max(e,c))
     assert num<=4*e*(t-above)<=4*num
     if 2**k*x>=2*e:assert 8*e*t>=x*(l-c)
     n+=1
print(n,'dyadic slices including formal lengths above the index')
