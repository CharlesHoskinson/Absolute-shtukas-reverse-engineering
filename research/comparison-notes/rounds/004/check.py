"""Evaluate Tate series at finite precision without floating point."""
from math import gcd
def eisen(q,M,N):
    e2=e4=e6=prod=1
    for n in range(1,N+1):
        z=pow(q,n,M)
        if not z:break
        t=z*pow(1-z,-1,M)%M
        e2-=24*n*t
        e4+=240*n**3*t
        e6-=504*n**5*t
        prod=prod*pow(1-z,24,M)%M
    return e2%M,e4%M,e6%M,prod
def check(p,d,a):
    N=4*d+4
    M=p**N
    x=a*p**d
    c=16*(1-x+x*x)
    h=32*(1+x)*(2*x-1)*(x-2)
    invj=16*x*x*(1-x)**2*pow(c**3,-1,M)%M
    q=0
    for i in range(N):
        E2,E4,E6,P=eisen(q,M,N)
        new=invj*E4**3*pow(P,-1,M)%M
        if new==q:break
        q=new
    else:raise AssertionError('iteration')
    assert (E4**3-E6**2-1728*q*P)%M==0
    R=h*pow(c,-1,M)%M
    s=-R*E4*pow(E6,-1,M)%M
    assert (s*s*E4-c)%M==0 and (-s**3*E6-h)%M==0
    T=-s*E2%M
    w=(4*(1+x)-T)*pow(12,-1,M)%M
    assert (4*T-16+8*x+3*x*x)%p**(3*d)==0
    assert (16*w-8*x-x*x)%p**(3*d)==0
    assert (8*(3*w*w-2*(1+x)*w+x)+3*x*x)%p**(3*d)==0
    assert gcd(M,T-R)==p**(2*d+(p==5))
    assert gcd(M,2*w-x)==p**(2*d)
count=0
for p in [5,7,11,13,17,19,23,29,31]:
    for d in range(1,9):
        for a in range(1,p):
            check(p,d,a)
            count+=1
print(count,'Legendre specializations checked, depths 1 through 8')
