"""Finite exact checks of 74a-hodge-all-sharp.md, standard library only.

Integer polynomial arithmetic certifies the derivative divisions for d=2,3.
Prime-to-coefficient finite-field checks cover additional moderate degrees
without expanding the extremely high-degree Belyi polynomial.
"""
from fractions import Fraction
from math import gcd

def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a

def add(a, b):
    c = [0]*max(len(a), len(b))
    for j, v in enumerate(a):
        c[j] += v
    for j, v in enumerate(b):
        c[j] += v
    return trim(c)

def scale(a, v):
    return trim([v*x for x in a])

def mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                if v:
                    c[i+j] += u*v
    return trim(c)

def power(a, n):
    r = [1]
    while n:
        if n & 1:
            r = mul(r, a)
        n //= 2
        if n:
            a = mul(a, a)
    return r

def exactdiv(a, b):
    a = a[:]
    q = [0]*(len(a)-len(b)+1)
    for k in range(len(q)-1, -1, -1):
        q[k], rem = divmod(a[k+len(b)-1], b[-1])
        assert rem == 0
        for j, v in enumerate(b):
            a[k+j] -= q[k]*v
    assert not any(a)
    return trim(q)

def derivative(a):
    return [j*a[j] for j in range(1, len(a))]

def valuation(a):
    return next(i for i, x in enumerate(a) if x)

def certify(d):
    # v=V/A, A=(d+1)^d.  t=T/B, B=a^a b^b.
    a, A = d**d, (d+1)**d
    b = A-a
    e, h = d*b, d*(d+1)*A
    B = a**a*b**b
    V = power([d+1]+[0]*(d-1)+[-(d+1), d], d)
    T = mul(power(V, a), power(add([A], scale(V, -1)), b))
    BT = add([B], scale(T, -1))
    zd1 = [-1]+[0]*(d-1)+[1]
    assert len(T) == h+1 and valuation(T) == e
    assert Fraction(T[e+1], T[e]) == Fraction(-b*d,d+1)
    exactdiv(BT, zd1)
    # h*B*P = z^(d-1)*h*T*(B-T)/(T'*(z^d-1)).
    # The wide extra denominator avoids divisibility issues if a leading
    # coefficient of T' does not divide all intermediate integer coefficients.
    c = h
    try:
        H = exactdiv([0]*(d-1)+scale(mul(T, BT), c),
                     mul(derivative(T), zd1))
    except AssertionError:
        c = h*e*d*(d+1)**(d+1)
        H = exactdiv([0]*(d-1)+scale(mul(T, BT), c),
                     mul(derivative(T), zd1))
    assert len(H) == h+1 and valuation(H) == d
    assert Fraction(H[d], c*B) == Fraction(-1, e)
    assert Fraction(H[-1], c*T[-1]) == Fraction(-1, h)
    assert mul(H, mul(derivative(T), zd1)) == [0]*(d-1)+scale(mul(T, BT), c)
    # The derivative identity certifies the exact quotient polynomial.
    # The order of vanishing at each ordinary factor then follows as in section 2.
    print(f"d={d} h={h} e={e}   exact Belyi polynomial certificate passed")

def check_models():
    points = 0
    for d in range(2, 26):
        a, A = d**d, (d+1)**d
        b, h = A-a, (d+1)*d*A
        for p in (101, 127, 131, 167, 193):
            if (a*b*A*h*(d+1)) % p == 0:
                continue
            c = d*pow(d+1, -1, p) % p
            gamma = pow(c, d, p)
            normalizer = pow(gamma, a, p)*pow(1-gamma, b, p) % p
            for z in range(p):
                zd = pow(z, d, p)
                u = zd*(1-c*z) % p
                v = pow(1-u, d, p)
                t = pow(v, a, p)*pow(1-v, b, p)*pow(normalizer, -1, p) % p
                if zd == 1:
                    assert t == 1
                if z == 0:
                    assert t == 0
                vp = -d*d*pow(z, d-1, p)*(1-z)*pow(1-u, d-1, p) % p
                tp = vp*(a-A*v)*pow(v, a-1, p)*pow(1-v, b-1, p) \
                    *pow(normalizer, -1, p) % p
                if tp == 0:
                    assert t in (0, 1)
                b2, b4 = 4*(1-2*t), -2*t*(1-t)
                C, D = 16*(1-t+t*t), -b2**3+36*b2*b4
                assert (C**3-D**2-1728*16*t*t*(1-t)**2) % p == 0
                if t in (0,1):
                    assert (D+b2*C) % p == (C-b2*b2) % p == 0 and C % p
                points += 1
    print(f"{points} finite-field checks of critical values and invariants")

def crt(a, m, b, n):
    assert gcd(m,n) == 1
    return (a+(b-a)*pow(m,-1,n)*m) % (m*n)

def check_parameters():
    tests = 0
    for d in range(2, 20):
        # A collection of local congruence data checks the progression
        # construction of section 3, independently of model coefficients.
        for primes in ((2, 3), (2, 3, 5, 7, 11)):
            J = 5
            q = 101
            L = 2*d
            modulus = 1
            for p in primes:
                modulus *= p**J
                if p != 3:
                    L *= (p-1)*p**(J-1)
            s = crt(1, modulus, 1+q, q*q)
            n = L*q*(q-1)
            m = crt(0, L, 1, q)
            assert m % (2*d) == 0
            assert (pow(s, m, q*q)-pow(3, n, q*q)) % (q*q) == q
            for p in primes:
                if p != 3:
                    assert (pow(s, m, p**J)-pow(3, n, p**J)) % p**J == 0
            tests += 1
    print(f"{tests} progression and Eisenstein checks passed")

if __name__ == "__main__":
    for d in (2, 3):
        certify(d)
    check_models()
    check_parameters()
