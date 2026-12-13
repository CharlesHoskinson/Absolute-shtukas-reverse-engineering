"""Use IR70 with a custom Eisenstein relation for a relative wild tower."""
from functools import lru_cache
from fractions import Fraction as Q
from check_absolute import cost
import check_filtered
b=16
E=2*b
# pi^2=2 and z^b=pi*(1+z). Hence z^E=2(1+z)^2 and
# pi=z^b/(1+z) is computed by geometric expansion modulo four.
def powers(p,e,u,mod):
    assert (p,e,u)==(2,E,0)
    @lru_cache(None)
    def power(i):
        if i<E:return tuple(int(i==k) for k in range(E))
        return tuple((2*a+4*c+2*d)%mod for a,c,d in
            zip(power(i-E),power(i-E+1),power(i-E+2)))
    return power
z=powers(2,E,0,4)
pi=tuple(sum((-1)**i*z(i+b)[k] for i in range(2*E))%4 for k in range(E))
assert all((pi[k]+sum(t*z(i+1)[k] for i,t in enumerate(pi))-z(b)[k])%4==0 for k in range(E))
assert all((sum(x*y*z(i+j)[k] for i,x in enumerate(pi) for j,y in enumerate(pi))-2*int(k==0))%4==0 for k in range(E))
orig=check_filtered.power_ring
for C in [[[(0,1)]],[[(0,1)],[(2,1)]]]:
    old=cost(2,3,0,2,0,C,2,True)[1]
    A=[[tuple((v*y+int(i==0)*u)%4 for i,y in enumerate(pi)) for u,v in row] for row in C]
    check_filtered.power_ring=powers
    try:
        new=cost(2,3,0,E,0,A,2,True)[1]
    finally:check_filtered.power_ring=orig
    # The derivative b*z^(b-1)-pi has z-valuation b.
    assert 0<=old-new<=Q(7*b+10,16*E)<Q(b,2*E)<Q(7,16)
    print('codimension',len(C),'source',old,'target',new,'gain',old-new,'charge',Q(b,2*E))
