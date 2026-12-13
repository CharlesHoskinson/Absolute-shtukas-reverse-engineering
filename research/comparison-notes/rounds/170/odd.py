import sys

sys.path.insert(0, sys.argv[1])
from tame import TameField, Q, MU, multiply as mul, power, divide

for J in (7, 15, 23, 31):
    result = []
    for p, j in ((5, 1), (43, 3)):
        o = J * pow(j, -1, 32) % 32
        f = TameField(p)
        r, s, lam = f.marked_leads(o)
        w = mul(power(lam, -2), power(f.zeta(8, 1), -1))
        if j == 1:
            w = f.negate(w)
        assert f.equal(power(w, 2), s)
        X = mul(f.rational(Q(-1, 4)), power(f.zeta(16, 1), -j), (Q(j, 8) - 1, Q(0)))
        b = mul(f.rational(4), power(s, 3))
        lead = X if j == 1 else divide(b, X)
        assert lead[0] == Q(-7, 8)
        M = divide(lead, mul(f.rational(2), s, f.sqrt_two(o), w))
        assert f.equal(power(M, 2), w)
        result.append(f.exact_offset(M, MU, 8, o))
        assert result[-1] == 5 and f.exact_offset(f.negate(M), MU, 8, o) == 1
    print(J, result, (result[0] ^ result[1]) // 4)
