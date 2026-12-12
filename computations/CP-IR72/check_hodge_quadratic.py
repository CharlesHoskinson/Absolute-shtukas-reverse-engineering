"""Finite exact checks for 74b-hodge-quadratic.md, using only Python's standard library.

The symbolic proof in the note works for all parameters. The computations
check 240 real quadratic models including nonsquarefree G.
"""
from dataclasses import dataclass
from math import gcd, isqrt

def v2(n):
    assert n != 0
    return (n & -n).bit_length() - 1

def sqrt_two_adic(z, digits):
    # The branch equal to 1 modulo 4.
    assert z % 8 == 1
    r = 1
    for j in range(3, digits):
        if (r*r-z) % (1 << (j+1)):
            r += 1 << (j-1)
    assert (r*r-z) % (1 << digits) == 0
    return r

@dataclass(frozen=True)
class Quadratic:
    s: int
    t: int
    G: int

    def coerce(self, other):
        if isinstance(other, Quadratic):
            assert self.G == other.G
            return other
        assert type(other) is int
        return Quadratic(other, 0, self.G)

    def __add__(self, other):
        q = self.coerce(other)
        return Quadratic(self.s + q.s, self.t + q.t, self.G)

    __radd__ = __add__

    def __neg__(self):
        return Quadratic(-self.s, -self.t, self.G)

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        q = self.coerce(other)
        return Quadratic(self.s*q.s+self.G*self.t*q.t,
                         self.s*q.t+self.t*q.s, self.G)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        if n == 0:
            return self.coerce(1)
        if n & 1:
            return self*(self**(n-1))
        half = self**(n//2)
        return half*half

    def at(self, root):
        return self.s + self.t*root

    def conj(self):
        return Quadratic(self.s, -self.t, self.G)

    def divisible(self, n):
        return self.s % n == 0 and self.t % n == 0

def check(n, m, ell):
    A, B = 3**n, 2**m
    X, Y, G = A*(A*A-3*B*B), B*(3*A*A-B*B), A*A+B*B
    assert G % 8 == 1 and isqrt(G)**2 != G and G % 3
    a, b = X*X, G**3
    assert b == a+Y*Y and gcd(a, b) == 1 and v2(Y) == m
    m0 = (ell*G-B*B)*(A*A-3*B*B)*(3*A*A-B*B)
    assert m0 % 32 == (m0-a) % G == 0
    # The displayed quotient of X*Y already contains all its odd primes.
    assert m0 % (X*Y//(A*B)) == 0 and (X//A) % 3 == 0
    mbar = m0-a
    Z = Quadratic(0, G, G)
    h = X*Z
    assert Z**2 == Z.coerce(b)
    assert h**2 == h.coerce(a*b)
    alpha, beta = -(a+b)+2*h, -(a+b)-2*h
    assert alpha*beta == h.coerce((a-b)**2)
    a1, b1 = -alpha, beta-alpha
    S, U = a1+b1, a1-b1
    assert a1 == (X-Z)**2 and U == (X+Z)**2
    assert S == U-8*h and b1 == -4*h and S**2-U**2 == -16*h*a1
    m1 = 2*mbar+a+b
    m2 = 2*(m1+alpha)+S
    assert m2 == 4*mbar+a+b-2*h
    C, D, T = 4*S**2-3*U**2, 9*S*U**2-8*S**3, 3*m2-2*S
    assert T == 12*mbar+a+b+6*h
    Delta = C**3-D**2
    assert 4*Delta == -1728*h*U**4*a1
    # Non-rationality is necessary for the density argument. It holds
    # everywhere in this test range, though the proof discards finitely many.
    assert (C**3)*Delta.conj() != (C.conj()**3)*Delta
    assert (C-a*a).divisible(G) and (D-a**3).divisible(G)
    assert (T-a).divisible(G) and (D-T*C).divisible(G)
    assert (C-T**2).divisible(G)
    assert (U-a).divisible(G) and (a1-a).divisible(G)
    # Work to higher precision than any local height or congruence tested.
    root = sqrt_two_adic(G, 32*m+128)
    branches = []
    for r0 in [root, -root]:
        z = Z.at(r0)
        s, u, c, d, t = [value.at(r0) for value in (S, U, C, D, T)]
        assert sorted([v2(X-z), v2(X+z)]) == [1, 2*m-1]
        plus = v2(X-z) > 1
        branches.append(plus)
        if plus:
            scale, r, nv, dv = 4, -s, 2, 4*m-8
            assert v2(s) == v2(u) == 2
        else:
            scale, r, nv, dv = 8, 0, 4, 16*m-32
            assert v2(s) == 3 and v2(u) == 4*m-2
        f = r*(r*r+2*s*r+u*u)
        fp = 3*r*r+4*s*r+u*u
        assert (3*r+2*s-scale**2//4) % scale**2 == 0
        assert fp % (2*scale**4) == f % (2*scale**6) == 0
        assert (m2.at(r0)+r) % (2*scale**2) == 0
        assert (v2(c), v2(d), v2(t)) == (2*nv, 3*nv, nv)
        assert v2(Delta.at(r0)) == dv+6*nv+6
        assert (D-T*C).at(r0) % (1 << (3*nv+3)) == 0
        # Independently recompute from the integral dyadic Weierstrass form.
        a2 = (3*r+2*s-scale**2//4)//scale**2
        a4, a6 = fp//scale**4, f//scale**6
        B2, B4, B6 = 1+4*a2, 2*a4, 4*a6
        Cmin = B2*B2-24*B4
        Dmin = -B2**3+36*B2*B4-216*B6
        Tmin = 12*((m2.at(r0)+r)//scale**2)-B2
        # At a finite approximation of the 2-adic root, expressions formed
        # before and after reduction modulo (sqrt(G)^2-G) agree to precision.
        prec = 1 << (20*m+80)
        assert (Cmin*2**(2*nv)-c) % prec == 0
        assert (Dmin*2**(3*nv)-d) % prec == 0
        assert (Tmin*2**nv-t) % prec == 0
    assert sorted(branches) == [False, True]
    return G

def squarefree_part(g):
    p, ret = 3, 1
    while p*p <= g:
        count = 0
        while g % p == 0:
            g //= p
            count += 1
        if count % 2:
            ret *= p
        p += 2
    return ret*g

def main():
    models = 0
    Gs = set()
    for n in range(1, 9):
        for m in range(4, 14):
            for ell in (32, 64, 224):
                Gs.add(check(n, m, ell))
                models += 1
    nonsqf = sum(squarefree_part(g) != g for g in Gs)
    assert nonsqf
    print(f"{models} quadratic curves, {2*models} minimal dyadic frames")
    print(f"{len(Gs)} different G, {nonsqf} with nontrivial square factor")
    print("All discriminant, lift, contact and field checks passed.")

if __name__ == "__main__":
    main()
