"""Finite integer checks of necessary conditions only."""
from fractions import Fraction as F
from itertools import product
def counts(a,s,l,n,extra):
 for i,j,k in product(range(a+1),repeat=3):
  if max(i,j+extra,k)+l>a+s or i+j+k>a:continue
  rest=a-i-j-k
  rem=n-i-2*j-3*k
  if (rest==0 and rem==0) or (rest>0 and rem>=4*rest):return True
 return False
def feasible(d,l):
 pairs=set()
 for p,q,r in product(range(l,d+1),repeat=3):
  if max(p+q,q+r,p+r)>d or p+q+r<d+l:continue
  s=3*d-2*(p+q+r)
  if not all(counts(a,s,l,d,1) for a in [p,q]):continue
  for c in range(r,d):
   if d==8 and (d-c)%2==0:continue
   if counts(r,s,l,c,0):pairs.add((tuple(sorted((p,q,r))),s))
 return sorted(pairs)
for d,l in [(5,2),(7,3),(8,3)]:
 out=feasible(d,l)
 print('degree',d,'order',l,'radical degrees and residual sum',out)
 if d==7:assert not out
 if d==8:assert set(out)<={((3,3,5),2),((3,4,4),2)}
seen=[]
for n in [3,5,7,8]:
 for a in range(1,(n+1)//2):
  b=n-2*a
  y=F(b,a)
  h=1-y
  k=y*(y-1)/2
  if k>=h*h and 2*k!=3*h*h:seen.append((a,b))
assert seen==[(2,4)]
print('real linear factors require',seen)
