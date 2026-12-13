"""Exact cubic dynamics, including cancellation at 3 and a finite-field order check."""
from math import gcd
from sympy import symbols, cancel, primerange

def step(a,b):
    u,v=a+4*b,a-8*b
    g=gcd(u**3,27*a*a*b)
    assert g==(27 if (a+b)%3==0 else 1)
    A,B=-u**3//g,27*a*a*b//g
    assert A+B==-(a+b)*v*v//g
    assert gcd(A,B)==1 and A%2
    assert gcd(B,16)==gcd(b,16) and gcd(A+B,16)==gcd(a+b,16)
    return A,B

def ord3(n):
    assert n
    i=0
    while n%3==0:
        n//=3
        i+=1
    return i

def symbolic():
    t=symbols('t')
    def f(z):
        return -(z+4)**3/(27*z*z)
    # y²=x³+D.  Scale x to 1 and D to 1/t, write y times the slope.
    Y=1+1/t
    x2=9/(4*Y)-2
    yslope=(3*(1-x2)/2-2*Y)/(x2-1)
    x3=yslope**2/Y-1-x2
    assert cancel(t*x3**3-f(f(t)))==0

def primes():
    seen=[False,False]
    for p in primerange(5,400):
        # D=t²(t+1)³, P=(t(t+1),t(t+1)²)
        squares=[0]*p
        for i in range(p):
            squares[i*i%p]+=1
        for t in range(1,p-1):
            z=t
            visited=set()
            while z not in visited and z not in (0,p-1):
                if z in ((-4)%p,8%p):
                    V=z==8%p
                    seen[V]=True
                    n=len(visited)
                    D=t*t*(t+1)**3%p
                    order=1+sum(squares[(x**3+D)%p] for x in range(p))
                    assert order%(3**(n//2+1)*(1+V))==0
                    break
                visited.add(z)
                z=-(z+4)**3*pow(27*z*z,-1,p)%p
    assert all(seen)

def integer():
    cases=set()
    for start in range(1,32):
        if start%16==0:
            continue
        for a in range(-69,71,2):
            b=start
            if gcd(a,b)!=1 or (a+b)%16==0:
                continue
            seen=1
            exceptional=0
            for n in range(5):
                A,B=step(a,b)
                assert B>=b and (B//b)%2
                u,v=a+4*b,a-8*b
                exceptional+=max(ord3(u),ord3(v))>=3
                U,V=abs(u)//3**ord3(u),abs(v)//3**ord3(v)
                assert gcd(U,V)==gcd(U*V,abs(a*b*(a+b))*seen)==1
                assert A%(U**3)==(A+B)%(V**2)==0
                _,B2=step(A,B)
                assert B2%(U**6)==0
                seen*=U*V
                cases.add(((a+b)%3==0,ord3(u)>=3,ord3(v)>=3))
                a,b=A,B
            assert exceptional<=1
    assert len(cases)==4,cases
    # No signed cube numerator in either orientation with 2 as the even leg.
    assert all(abs(n) not in [k**3 for k in range(4)] for n in (3,5))
    for m in range(2,200,2):
        assert m**3<m**3+1<m**3+3<(m+1)**3

if __name__=='__main__':
    symbolic()
    integer()
    primes()
    print('Cubic identities, 3-adic exceptions, persistence and group orders checked.')
