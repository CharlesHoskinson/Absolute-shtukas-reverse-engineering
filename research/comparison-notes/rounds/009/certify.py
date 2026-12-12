"""Outward rational bounds for S, using only selected integer parameters."""
from fractions import Fraction as F
from pathlib import Path
def log_bounds(b):
    z=F(b-1,b+1)
    s=sum(2*z**i/i for i in range(1,81,2))
    return s,s+2*z**81/(81*(1-z*z))
a,b=log_bounds(2)
c,d=log_bounds(3)
e=F(1,2**80)
for row in Path(__file__).with_name('tune.txt').read_text().splitlines():
    j,q,n,m=map(int,row.split()[1:8:2])
    if j<4: continue
    assert q==5**j and q%8==1 and n>0 and m>80
    assert pow(3,n,5*q)==pow(2,m,5*q)
    assert 3**n < 1<<(m-80)
    ell0=(m+4)*a-n*d
    ell1=(m+4)*b-n*c
    v=F(9,q)
    assert ell0>0 and v>e
    lo=1-(v+e)*ell1/(1-e)**2
    hi=1-(v-e)*ell0
    assert lo*hi>0 and lo<=hi
    scale=10**12
    print('j',j,'S in units of 1e-12',min(abs(lo),abs(hi))*scale//1,
          -((-max(abs(lo),abs(hi))*scale)//1))
