from pathlib import Path
import sys
from fractions import Fraction as F
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'brox/f3bcdeb3/computations/CP-IR55'))
from check_qwitt import direct_smith
n=0
for p in (2,3,5):
 for e in range(2,9):
  c=0
  while p**c*(p-1)<e:c+=1
  for j in (0,1):
   for u in (0,1):
    S=lambda h:direct_smith(p,e,u,j,h)
    assert sum(S(c+1).values())==(e-1)*p**j
    assert S(2*c+2)==Counter({k+1:v for k,v in S(2*c+1).items()})
    if e==p and j==0:
     for h in range(1,6):assert S(h)=={h:p-1}
    n+=1
assert sum(direct_smith(2,4,0,0,1).values())<3
print(n,'Smith comparisons and early-rank negative control')
n=0
for e in range(1,9):
 for D in range(e,4*e+1):
  for m in range(D+1):
   for r in range(1,7):
    for w in range(9):
     for h in range(1,6):
      x=max(0,min(D,e*h)-m)
      y=max(0,min(r*D+w,r*e*h)-(r*m+w))
      assert y==max(0,min(r*(D-m),r*(e*h-m)-w))
      assert 0<=r*x-y<=w
      if h==1:assert r*x-y==min(r*x,w)
      n+=1
print(n,'marked length tests')
for p in (2,3,5,7):
 assert [max(0,min(2*p,h*p)-p) for h in (1,2)]==[0,p]
 for k in range(1,6):
  for b in range(k+1):
   for i in range(p):
    for j in range(i+1,i+p):
     slope=F(3*p**k,j-i)
     f=lambda x:p**k+slope*(x-i)
     for x in range(6):
      assert (f(x+F(1,p**b))/p**(k-b)).denominator%p
   if b:assert (F(p**k,p**b)/p**(k-b+1)).denominator%p==0
 for d in range(1,401):
  costs=[next(b for b in range(10) if j<=p**((1+2*b)*3)) for j in range(1,d+1)]
  assert sum(costs)==sum(max(0,d-p**((1+2*b)*3)) for b in range(10))
print('wild loss, affine poles, sharp one-digit failure and tail counts checked at four primes')
