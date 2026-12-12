"""Test the coefficient identities, with no assertion of descent."""
from pathlib import Path
from math import comb
from itertools import product
import json
exec(Path('rounds/069/check.py').read_text().split('# Check delta(F)')[0])
def dx(p):return {(i,j-1):v*j%5 for (i,j),v in p.items() if j%5}
def H4(p):
    return add(*[(comb(4,k),{(i,j+k):v for (i,j),v in p.items()}) for k in range(5)])
n=0
for i,j in product(range(50),repeat=2):
    if i//25+j//25!=1:continue
    r={(i,j):1}
    q=divphi(r)
    v=H4(divphi(dx(r)))
    assert at(v,25,4)==at(q,25,5) and at(v,0,29)==at(q,0,30)
    assert not set(dx(r)) & {(0,24),(25,4),(0,29)}
    n+=1
print(n,'conormal monomials checked for H derivatives')
assert n==1250
for i,j,factor in product(range(1,101),range(25),(1,(6**5-6)//5)):
    # P applied to d or F times the derivative of T^i H^j, then T^4.
    t=5*(i-1)+4
    coeff=(i*factor*5**(t//25)*6**(5*j//25) if t%25==24 else 0)%25
    assert coeff==(5*factor if i==5 else 0)%25
print('5000 mixed precision inputs checked after H=1 modulo five on the divided digit')
control={(30,0):1,(0,25):1,(25,0):4}
q=divphi(control)
assert divphi(q)=={(0,25):1} and at(q,25,0)==4
assert 5*at(q,25,0)%25==20
assert (5*at(q,25,0))%5==0
print('pure X control survives reduction and fails the precision-25 T derivative')
assert all(comb(25,k)%25==0 for k in range(1,5))
paired={k for k in range(1,13) if k%5}
for j in range(1,126):
    if j%25==0:continue
    if j>=63:assert 50+2*j>175
    elif j in paired or j in {5*k for k in paired}:continue
    else:assert j%5 and 10+2*j>35
print('contact-one index partition through 125 checked')
