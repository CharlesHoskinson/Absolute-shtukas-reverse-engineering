from math import gcd
from pathlib import Path
from csv import DictReader
from itertools import product
# For each relaxed pair check a second derivation using the index of an
# augmented evaluation lattice. Entries are valuations of full minors.
count=0
for p,d in product((5,7,11),range(1,8)):
 a,b=p*d,d+1
 for e,f,t in product(range(2*a+1),range(2*b+1),range(2*d+2)):
  M,m=max(e,f),min(e,f)
  g=max(1,min(2*d-t,M,d+max(-t,m-b)))
  # [1,Y,Y²],[1,Z,Z²],[1,X,X²] with p^(e+t),p^(f+t)
  # error columns in first two coordinates. Subtract projection length.
  proj=min(b,e+t,f+t)
  whole=min(b+2*d,e+t+d,f+t+d,e+f+2*t)
  assert g==max(1,whole-proj-t)
  loss=2*a-e+2*b-f+t
  assert loss+g>=2*d
  if e==2*a and f==2*b and t<2*d:assert loss+g==2*d
  count+=1
print(count,'precision and denominator settings')
root=Path(__file__).resolve().parents[2]
def strip(n):
 for p in 2,3:
  while n%p==0:n//=p
 return n
def support(n):
 p=5
 while p*p<=n:
  if n%p==0:
   z=1
   while n%p==0:n//=p;z*=p
   yield z
  p+=2
 if n>1:yield n
js=[]
for row in DictReader(open(root/'phase2/audit.tsv'),delimiter='\t'):
 L,R,H,j,D,J=(int(row[k]) for k in 'L R H j D residual_modulus'.split())
 u=H*j//D
 w=1
 for n,z in [(L,2*u-L),(R,2*(H-u)-R),(H,2*u-H)]:
  for q in support(strip(n)):w*=q*q//gcd(q*q,z)
 assert w==J and J*H*H>strip(L*R*H)**2
 js.append((J,L,R,H,j,D))
print(len(js),'lifts, smallest J',min(js),'first row',js[0])
print('J >= H, H², H³, H⁴', [sum(j>=h**k for j,l,r,h,_,_ in js) for k in range(1,5)])
