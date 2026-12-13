from fractions import Fraction
from math import gcd,prod

def factors(n):
    n=abs(n)
    assert n
    p=2
    while p*p<=n:
        e=0
        while n%p==0:
            e+=1
            n//=p
        if e:
            yield p,e
        p+=1
    if n>1:
        yield n,1

def verify(a,b):
    c=a+b
    assert c>0 and gcd(a,b)==1
    A,B,C=[dict(factors(t)) for t in (a,b,c)]
    primes=A.keys()|B.keys()|C.keys()
    r={p:(B.get(p,0)+2*A.get(p,0)+3*C.get(p,0))%6 or 6 for p in primes}
    D=(1 if b>0 else -1)*prod(p**r[p] for p in primes)
    def coord(E,n):
        z=Fraction(1)
        for p in primes:
            e=r[p]+E.get(p,0)-B.get(p,0)
            assert e%n==0
            z*=Fraction(p)**(e//n)
        return z
    x=coord(A,3)*(1 if a>0 else -1)
    y=coord(C,2)
    q=prod(p**((e-1)//6) for p,e in B.items())
    assert x.denominator==q*q and y.denominator==q**3
    assert x**3+D==y**2 and x**3/D==Fraction(a,b) and y**2/D==Fraction(c,b)
    if b%2:
        assert (r[2],dict(factors(x.numerator))[2],dict(factors(y.numerator))[2]) in {
            (3,1,2),(6,2,4),(3,1,3)}
        assert (y**2/D).numerator%2==0
    else:
        assert r[2]==B[2] and x.numerator%2 and x.denominator%2
    return D,x,y

if __name__=='__main__':
    for c in range(1,155,2):
        for b in range(-160,161,2):
            if b%16 and gcd(b,c)==1:
                verify(c-b,b)
    for c in range(2,155,2):
        for b in range(-159,160,2):
            if c%16 and gcd(b,c)==1:
                verify(c-b,b)
    D,x,y=verify(1,2*3**6)
    assert D%729==0 and D//729%3 and (x/9).denominator==9
    verify(1,2*3**13)
    print('Signed round trips and sixth-power normalization control checked.')
