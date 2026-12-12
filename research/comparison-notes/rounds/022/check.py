from math import gcd, comb, prod
from itertools import product
def digit(s):
    return (1-pow(s,4,25))//5%5
units=[x for x in range(25) if x%5]
assert all(digit(x*y)==(digit(x)+digit(y))%5 for x,y in product(units, repeat=2))
assert {((4*pow(2,-1,25)*x)**4-(4*x)**4)%25 for x in units}=={10}
assert -31*pow(8,-1,5)*2%5==1 and 3*pow(2,-1,5)*4**4%5==4
for d in [2,3,4]:
    assert 4*d+5*(4-(d-1))==25-d
    assert 20<25-d<25
for r in [1,2,3]:
    h=4-r
    c=[-sum(a**r*comb(a,b) for a in range(5))%5 for b in range(1,h+1)]
    assert c==[0]*(h-1)+[pow(prod(range(1,h+1)),-1,5)]
for d in [3,4]:
    exceptional=[s for s in units if (digit(s)-(3*s*s if d==3 else 0))%5==0]
    assert len(exceptional)==4
    print('exceptional unit residues',d,exceptional)
for a,b,c,d,coef,ps in [(17,108,125,3,2,(17,3,5)),(18,107,125,3,0,(3,107,5)),(17,608,625,4,1,(17,19,5)),(23,602,625,4,0,(23,7,5)),(83,9292,9375,5,None,(83,23,3))]:
    assert a+b==c and gcd(a,b)==1
    for q,p in zip((a,b,c),ps):
        assert all(p%r for r in range(2,p)) and q%p==0
        v=0
        while q%p==0:
            q//=p
            v+=1
        assert v%5
    s=(c//5**d*pow(16*a,-1,25))%25
    if d==5:assert s==1
    else:assert ((s*s if d==3 else 0)-digit(s)*pow(d,-1,5))%5==coef
    print('verified arithmetic inputs',a,b,c,s,digit(s))
for s in range(2,7):
    c=3*5**(5**s)
    mods=(5**(s+1),3,49,121)
    M=prod(mods)
    a=sum(x*(M//m)*pow(M//m,-1,m) for m,x in zip(mods,(3*pow(16,-1,mods[0]),1,7,c-11)))%M
    assert 0<a<M<c and gcd(a,c)==1 and a%49==7 and (c-a)%121==11 and (16*a-3)%mods[0]==0
print('CRT family verified for exponents 2 through 6')
