import sys

if __name__ == "__main__":
    sys.path.insert(0, sys.argv[1])
from tame import CUSPS, tame_log, valuation_unit, residue, rational_logs


def quartic(p, x, u):
    # work in residue field with basis 1,sqrt(3)
    assert pow(3, (p - 1) // 2, p) == p - 1
    if p == 7 and x == 4:
        (x,) = [t for t in range(x, p * p, p) if (t * t - 1290) % (p * p) == 0]
        k = 7
    else:
        k = 1
    a, b, c = 363 + 9 * x, 162 + 5 * x, 93 + 3 * x
    assert a % k == b % k == c % k == 0
    d = pow(u if k != 1 else 1, -1, p)
    a, b, c = [(z // k) * d % p for z in (a, b, c)]
    assert (a * a - 3 * b * b - 3 * c * c) % p == 0 and c != 0
    m, n = 1, 0
    for _ in range((p + 1) // 2):
        m, n = (m * a + 3 * n * b) % p, (m * b + n * a) % p
    assert m == 0 and n in (c, p - c)
    # Independent Frobenius test in F_p[T]/(T^4 - 2*a*T^2 + 3*c^2).
    # T^2 = a + b sqrt(3), so b*T*T^p = +/- c*(T^2-a).
    assert b != 0
    v = [1, 0, 0, 0]
    for _ in range(p + 1):
        v = [(-3 * c * c * v[3]) % p, v[0], (v[1] + 2 * a * v[3]) % p, v[2]]
    assert [b * z % p for z in v] == [-a * n % p, 0, n, 0]
    return 1 if n == c else 3


def log(x):
    return next(j for j in range(16) if pow(3, j, 17) == x % 17)


def value(p, sign, v, i):
    x = sign * 215 * pow(4, -1, p) % p
    u = residue(valuation_unit(CUSPS[p], p)[1], p)
    f = quartic(p, x, u)
    l, k = tame_log(-7, p)
    chi = (v * l + i * k) % 2
    cyc = v * log(p) if p != 17 else v * (8 - log(u)) + i * log(rational_logs(p)[0])
    phi = (v * f + 2 * i * int(p == 7 and sign == -1)) % 4
    psi = (cyc + 4 * phi + 8 * chi) % 16
    return psi


if __name__ == "__main__":
    total = 0
    for p, sign, v, i in [
        (5, 0, -41, -124),
        (43, 0, -1, 520),
        (7, -1, -9, 33),
        (7, 1, 10, 168),
        (17, -1, 11, 354),
        (17, 1, -10, -154),
    ]:
        psi = value(p, sign, v, i)
        print(p, sign, psi)
        total += psi
    assert total == 32
