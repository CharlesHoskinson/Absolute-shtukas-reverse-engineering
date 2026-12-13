"""Compare raw, restricted and exact-depth grids by independent CRT calculations."""
from math import gcd, lcm
from functools import cache

@cache
def rad(n):
    assert n > 0
    r = 1
    while n%2 == 0:
        n //= 2
    p = 3
    while p*p <= n:
        if n%p == 0:
            r *= p
            while n%p == 0:
                n //= p
        p += 2
    return r*n

def crt(d,n,t):
    assert gcd(d,n) == 1
    return d*(pow(d,-1,n)*t%n)

def check(limit):
    coverage=set()
    for b in range(2,limit+1,2):
        if b%16 == 0:
            continue
        for c in range(b-limit,b//2+1):
            if gcd(b,c)!=1:
                continue
            a=c-b
            H=max(b,abs(a),abs(c))
            E=(3*b-c)*(4*b-c)
            X=c*(3*b-c)**2
            Y=X-4*b**3
            assert Y == -a*a*(4*b-c)
            assert H*H<=E<=20*H*H
            D,B=rad(abs(a*c)),rad(b)
            R=D*B
            g=gcd(E,D)
            g0=gcd(rad(E),D)
            assert g == g0 and g in (1,3)
            raw=lcm(rad(abs(X)),rad(abs(Y)))
            assert raw==D*rad(E)//g
            start=crt(D,8*B,c+b)
            assert (E*start-crt(raw,8*B,X))%(8*B*raw)==0
            assert (8*E*R)//(8*B*raw)==E*g//rad(E)
            weak=raw//gcd(raw,E)
            assert weak*g==D
            if g==3:
                wrong=crt(weak,8*B,c+b)
                if wrong%D==0:
                    wrong+=weak*8*B
                assert wrong%D and E*wrong%raw==0 and (E*wrong-X)%(8*B)==0
            for j in (3,4,9,17):
                q=2**j
                n=2*q*B
                # u-X has valuation exactly j and is divisible by B.
                v=crt(weak,n,(X+q*B)*pow(E,-1,n))
                assert (v-start)%(8*R//g)==0
                step=2*q*R//g
                for w in (v-step,v,v+step):
                    u=E*w
                    assert u%raw==0 and (u-X)%n==q*B
                    assert (u-X)%(8*B)==0 and w%weak==0
                    assert (u+E*step//2-X)%n!=q*B
            coverage.add((b&-b,g))
    assert coverage=={(k,g) for k in (2,4,8) for g in (1,3)}
    print(f'All canonically ordered primitive inputs through H={limit} passed.')
    print('Overlap at 3 and the missing factor in naive cancellation detected in every dyadic class.')
    print('Exact depths 3, 4, 9 and 17 verified including failure at half a step.')

if __name__=='__main__':
    check(300)
