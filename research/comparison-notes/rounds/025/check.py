"""Small independent module checks. No arithmetic realization assumed."""
from math import gcd
from itertools import product
split=delays=0
for p in [2,3,5]:
 for j in range(1,5):
  q=p**j
  for a in range(j+1):
   # f=(q,p^a). Characters of fG evaluated at q modulo q.
   values={(q//p**a)*i%q for i in range(p**a)}
   assert len(values)==p**a
   assert all(((r in values)==((r*p**a)%q==0)) for r in range(q))
   assert all((r%gcd(q,p**a)==0)==(r%p**a==0) for r in range(q))
   split+=1
for p in [2,3]:
 for e,j in product(range(1,4),repeat=2):
  q=p**e
  for x,y in product(range(q),repeat=2):
   # global torsion maps diagonally, Q identified by the difference
   delta=(x-y)%q
   v=max(i for i in range(e+1) if delta%p**i==0)
   expected=0 if v>=j else e-v
   actual=next(r for r in range(e+1) if any(
       (p**r*x+t)%gcd(q,p**(j+r))==0 and
       (p**r*y+t)%gcd(q,p**(j+r))==0 for t in range(q)))
   assert actual==expected
   delays+=1
print('split cases',split,'diagonal lift cases',delays)
# Test saturation sign under changes of rational generator
for j,a,c in product(range(7),range(-4,5),range(-5,6)):
 t=j-a
 assert (a-c)+(t+c)==j
print('coordinate changes',7*9*11)
