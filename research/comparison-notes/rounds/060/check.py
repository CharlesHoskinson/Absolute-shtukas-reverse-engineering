from fractions import Fraction as F
from math import gcd, prod
from runpy import run_path
from sympy import factorint,isprime
src=run_path('brox/3c9706c2/computations/CP-IR38/check_gaussian.py')
v,power,g=map(src.get,['valuation','power','g_bounds'])
def data(A,B,k):
    Y,X=power((A,B),k)
    d=2**(k//2)
    assert Y%d==X%d==0
    Y,X=Y//d,X//d
    D=(A*A+B*B)//2
    H=D**k
    assert X*X+Y*Y==H and gcd(X,Y)==1 and X%A==0
    return X,Y,D,H,X*X-(X//A)*B*Y
cnt=bad=0
for k in range(2,42,2):
    for A in range(3,100,2):
        for B in range(1,90,2):
            if gcd(A,B)>1: continue
            X,Y,D,H,u=data(A,B,k)
            for p in factorint(A):
                assert v(X,p)==v(A,p)+v(k,p)
                assert (u%p==0)==(k%p==0)
                cnt+=1
                bad+=k%p!=0
print('Denominator prime tests',cnt,'including',bad,'grid rejections')
for n in range(1,11):
    a=3**n
    for b in range(a+32,a+400,32):
        if b%3==0:continue
        X,Y,D,H,u=data(a**3,b**3,6)
        assert v(X**2,3)==6*n+2 and v(Y**2,2)>=8
        if n>=7: assert H <= (3**(6*n+2))**6
print('Fixed r=3 control, depths', [6*n+2 for n in range(1,11)])
def residue(A,B):
    X,Y,D,H,u=data(A,B,6)
    L=X**2
    assert H<20*L and H<20*(H-L)
    gl,gu=g(L,H,400)
    hl,hu=g(H-L,H,400)
    wl,wu=(1-gu-hu)/2,(1-gl-hl)/2
    lo,hi=H*(1+gl-hu)/2-u,H*(1+gu-hl)/2-u
    assert wl>0 and lo*hi>0
    return lo,hi,wl,wu
# Rational bracket at a compact branch of the real equation.
lo,hi=F(3,20),F(39,200)
def sign(x):
    A,B=x.denominator,x.numerator
    Y,X=power((A,B),6)
    L,H=X**2,X**2+Y**2
    gl,gu=g(L,H,400)
    hl,hu=g(H-L,H,400)
    z=(L-x*X*Y)/H
    l,h=(1+gl-hu)/2-z,(1+gu-hl)/2-z
    assert l*h>0
    return 1 if l>0 else -1
assert sign(lo)==1 and sign(hi)==-1
for _ in range(42):
    mid=(lo+hi)/2
    if sign(mid)>0:lo=mid
    else:hi=mid
print('Root bracket',lo,hi)
def grid(A,B):
    X,Y,D,H,u=data(A,B,6)
    t=A*A+B*B
    terms=[A,B,3*A*A-B*B,A*A-3*B*B,A-B,A+B,t-4*A*B,t+4*A*B,t]
    assert prod(terms)==64*X*Y*D and v(Y*Y,2)>=8
    primes=set()
    for m in map(abs,terms):
        assert 0<m<2**64
        f=factorint(m)
        assert prod(p**e for p,e in f.items())==m and all(isprime(p) for p in f)
        primes.update(f)
    core=abs(X*Y)*D//(A*B)
    fresh=prod(p for p in primes if B%p==0 and 6%p)
    assert prod(primes)==prod(p for p in primes if core%p==0)*fresh
    assert all((u if X*D%p==0 else H-u)%p==0 for p in primes)
    assert (H-u)%8==0
    N=prod(primes)
    l,h,wl,wu=residue(A,B)
    q=(l+2*N)//(4*N)
    assert h<4*q*N+2*N and l>4*q*N-2*N
    l,h=l-4*q*N,h-4*q*N
    assert l*h>0
    return q,max(abs(l),abs(h))/(H*wl)
for n in range(6,19):
    A=3**n
    B=A+16*((A*lo-A)//16)
    if B%3==0:B-=16
    q,U=grid(A,B)
    assert q==0 and U<F(242,A)
    print('n',n,'B',B,'nearest shift',q,'size below',1+int(A*U),'over A')
q,U=grid(81,17)
assert q==-2 and U<F(96,1000)
print('Alternative lift control: A=81 B=17 shift',q,'size below 0.096')
