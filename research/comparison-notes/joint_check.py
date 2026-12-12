"""Exact arithmetic smoke tests. No external packages."""
from fractions import Fraction as Q
from math import gcd, prod

def primes(n):
    d = 2
    while d*d <= n:
        if n%d == 0:
            yield d
            while n%d == 0:
                n //= d
        d += 1
    if n > 1:
        yield n

def jet(n, m=1):
    # value and q d/dq at 1 for [n]_(q^m)
    return n, sum(m*i for i in range(n))

def test(a,b):
    c = a+b
    assert gcd(a,b)==1
    R = prod(primes(a*b*c))
    for m in (1,2,3,5,6,15):
        A,B,C = [jet(n,m) for n in (a,b,c)]
        assert A[1]+m*a*b+B[1]==C[1]
        u = 2*(Q(A[1],a)-Q(C[1],c))
        v = 2*(m*a+Q(B[1],b)-Q(C[1],c))
        assert (u,v)==(-m*b,m*a)
    # w with det((-b,a),w)=1 by Euclid
    s = (-pow(a,-1,b))%b if b>1 else 0
    t = (-1-a*s)//b
    assert -b*t-a*s==1
    def member(x,y):
        return all(
            (x if b%p==0 else y if a%p==0 else x-y)%p==0
            for p in primes(a*b*c))
    assert member(-b,a) and member(R*s,R*t)
    for p in primes(R):
        assert not member((R//p)*s,(R//p)*t)
    return (a,b,c,R,a*a+b*b,Q(R*R,a*a+b*b))

if __name__=='__main__':
    for pair in [(1,8),(3,125),(1,80),(2,243),(1,2**10)]:
        print(test(*pair))
    print(sum(1 for c in range(2,101) for a in range(1,c)
              if gcd(a,c)==1 and test(a,c-a)), 'coprime triples tested through c=100')
