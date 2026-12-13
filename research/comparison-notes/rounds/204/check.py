"""Exhaust signed primitive inputs, including both orders of the odd terms."""
from math import gcd
from functools import cache

def v2(n):
    assert n
    return (n & -n).bit_length()-1

@cache
def odd_rad(n):
    assert n > 0
    n >>= v2(n)
    r, p = 1, 3
    while p*p <= n:
        if n%p == 0:
            r *= p
            while n%p == 0:
                n //= p
        p += 2
    return r*n

def rad(*terms):
    from math import lcm
    return lcm(*(odd_rad(abs(n)) for n in terms))

def depth(x,y,z):
    g = gcd(x,y,z)
    assert x+y == z
    return v2(x*y*z)-3*v2(g)

def check(limit):
    cases = set()
    for b in range(2,limit+1,2):
        k = v2(b)
        if k > 3:
            continue
        for c in range(b-limit,limit+1):
            if gcd(b,c) != 1:
                continue
            a = c-b
            H = max(abs(a),b,abs(c))
            d = 3 if k == 1 else 2
            if d == 3:
                x,y,z = c*(3*b-c)**2, a*a*(4*b-c),4*b**3
                E = (3*b-c,4*b-c)
                if a+c == 0:
                    assert (a,b,c) == (-1,2,1)
                elif v2(a+c) == 2:
                    for u,v in ((a,b),(b,-c),(-c,a)):
                        assert depth(u*u,v*v-u*u,v*v) < 4
                        assert depth((u-v)**2,4*u*v,(u+v)**2) < 4
                else:
                    assert depth(a*a,c*c-a*a,c*c) >= 4
            else:
                x,y,z = a*a,4*b*c,(b+c)**2
                E = (b+c,)
            assert gcd(x,y) == 1 and depth(x,y,z) == (5 if d == 3 else k+2)
            assert H**d <= 64*max(map(abs,(x,y,z))) <= 64*20*H**d
            common = gcd(rad(a,b,c),rad(*E))
            assert common in ((1,3) if d == 3 else (1,))
            assert rad(x,y,z)*common == rad(a,b,c)*rad(*E)
            cases.add((k,common))
    assert cases == {(1,1),(1,3),(2,1),(3,1)}
    print(f'Signed primitive inputs H <= {limit} verified up to simultaneous sign.')
    print('Shared 3 occurs at (1,2,3). Both quadratic forms fail there in every order.')
    assert gcd(rad(1,2,3),rad(3,5)) == 3

if __name__ == '__main__':
    check(240)
