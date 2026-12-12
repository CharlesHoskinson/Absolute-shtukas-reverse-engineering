from fractions import Fraction as F

def v(q, p=5):
    q = F(q)
    if not q:
        return float('inf')
    n, m = abs(q.numerator), q.denominator
    count = 0
    while n % p == 0:
        n //= p
        count += 1
    while m % p == 0:
        m //= p
        count -= 1
    return count

def R(x):
    return 2*(1+x)*(2*x-1)*(x-2)/(x*x-x+1)

p = 5
for x in (F(215,96), F(80000,533871)):
    d = v(x)
    A, B = p*d, d+1
    y, z = x**p, 1-(1-x)**p
    slope = (R(z)-R(y))/(z-y)
    assert (v(y), v(z), v(z-y), v(slope), v(slope+2)) == (A,B,B,0,B)
    assert v(R(x)-4+2*x) >= 2*d
    assert v((x-y)*(x-z)) == 2*d
    for f in (lambda u:u*u, lambda u:p**B*(u-y), lambda u:F(p**(2*A))):
        assert v(f(y)) >= 2*A and v(f(z)) >= 2*B and v(f(x)) >= 2*d
    assert v(p**B*p*y) == B+A+1 < 2*A
    assert v(p**(A-1)*p*y) == 2*A
    print(x, "d, A, B, base depth, grid index", d,A,B,2*d,p**(2*d-1))
w = F(3800,13689)
T = 4*(1+x)-12*w
assert v(T-R(x)) == v(2*w-x) == 2
assert (2*3800-x*13689).denominator % p
print("5-adic discrepancy at the grid minimum", v(T-R(x)))
