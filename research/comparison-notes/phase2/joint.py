"""Audit the simultaneous three-chart condition on the exact existing grid."""
from collections import Counter
from pathlib import Path
from math import gcd
def strip(n):
 for p in (2,3):
  while n%p==0:n//=p
 return n
def rad(n):
 i=5;r=1
 while i*i<=n:
  if n%i==0:
   r*=i
   while n%i==0:n//=i
  i+=2
 return r*n
root=Path(__file__).resolve().parent
rows=(root.parent/'hodge-grid-4194304.tsv').read_text().splitlines()[1:]
filters=Counter(); passes=Counter(); triples={}; prices={}
with (root/'audit.tsv').open('w') as out:
 print('L R H j D scalar_index section_index L_ok R_ok H_ok residual_modulus'.replace(' ','\t'),file=out)
 for line in rows:
  lo,hi,H,L,R,j,D=map(int,line.split());u=j*(H//D)
  assert H==L+R and H%D==0 and gcd(L,R)==1 and 0<u<H
  A,B,C=map(strip,(L,R,H));prod=A*B*C;r=rad(prod)
  checks=tuple(int(z%(n*n)==0) for z,n in [(2*u-L,A),(2*u-H-L,B),(2*u-H,C)])
  assert 0 < abs(3*u**2-2*(L+H)*u+L*H) < H**2
  if prod>=H:assert not all(checks)
  rem=prod**2//gcd(prod**2,3*u**2-2*(L+H)*u+L*H)
  assert (rem==1)==all(checks)
  assert all(checks)==(all(((2*u-L)%A**2==0,(2*(H-u)-R)%B**2==0,(2*u-H)%C**2==0)))
  assert prod*r*(prod**2//r)==prod**3
  filters[sum(checks)]+=1
  if hi<10**50:passes[sum(checks)]+=1
  triples[L,R,H]=triples.get((L,R,H),False) or hi<10**50
  prices[L,R,H]=prod*r,prod**2//r
  print(L,R,H,j,D,*prices[L,R,H],*checks,rem,sep='\t',file=out)
print('rows',len(rows),'triple count',len(triples),'subunit triples',sum(triples.values()))
print('number of charts passed',filters,'subunit lifts',passes)
for i in (0,1):
 print('cost index >= H^k, k=1,2,3,4,5,6',[sum(v[i]>=k[2]**m for k,v in prices.items()) for m in range(1,7)])
print('minimum triple prices',prices[80000,453871,533871])
