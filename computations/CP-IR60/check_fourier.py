"""Exact Fourier and horizontal-curve checks for CP-IR60, standard library."""
from fractions import Fraction
from math import comb
from random import Random


def binomial(x, k):
    acc = Fraction(1)
    for i in range(k):
        acc = acc * (x-i) / (i+1)
    return acc


def check_fourier():
    # The characters split the sampling map into rational blocks.
    count = denominators = 0
    for M in (1, 2, 3, 4, 5, 6, 8, 12, 16, 24, 32):
        for nu in range(1, 9):
            for b in range(M):
                # v[k,h] as in (11), followed by Z -> X-1.
                binoms = [[binomial(Fraction(j-b, M), k)
                           for j in range(nu)] for k in range(nu)]
                v = [[sum((-1)**(h-j)*comb(h, j)*binoms[k][j]
                          for j in range(h+1)) for h in range(nu)]
                     for k in range(nu)]
                inv = [[sum(v[k][h] * (-1)**(k-i) * comb(k, i)
                            for k in range(i, nu)) for h in range(nu)]
                       for i in range(nu)]
                for row in inv:
                    for z in row:
                        # Include the 1/M from Fourier inversion.
                        assert (z * M**(2*nu-1) / M).denominator == 1
                        denominators += 1
                for i in range(nu):
                    for j in range(nu):
                        actual = sum(inv[i][h]*comb(b+M*j, h) for h in range(nu))
                        assert actual == int(i == j)
                        count += 1
    print("rational inverse entries", count, "denominator checks", denominators)


def mult(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def power(a, n):
    c = [1]
    for _ in range(n):
        c = mult(c, a)
    return c


def translate(a, x):
    return [sum(c*comb(i, j)*x**(i-j) for i, c in enumerate(a[j:], j))
            for j in range(len(a))]


def check_horizontal():
    # g_Q(t)^(-1) g_Q(t+v) computed directly vs the high-order tail.
    rng = Random(606)
    count = 0
    for w in range(2, 9):
        for d in (w-1, w, 2*w, 3*w+1):
            Q = [rng.randrange(-25, 26) for _ in range(d+1)]
            for a in (1, 2, 7):
                for x in (-5, -1, 0, 3):
                    for v in (-4, -2, 0, 3):
                        def row(t):
                            return [a**(w-1-j)*c for j, c in enumerate(translate(Q, t)[:w])]
                        left = translate(row(x), a*v)
                        right = row(x+v)
                        coeff = translate(Q, x)
                        for j in range(w):
                            val = right[j]-left[j]
                            tail = sum(coeff[h]*comb(h, j)*v**(h-j) for h in range(w, d+1))
                            assert val == a**(w-1-j)*tail
                            if v:
                                assert val % (v**(w-j)) == 0
                            else:
                                assert val == 0
                            count += 1
    print("horizontal identities", count)


def check_trace():
    # Split examples over Q with nonmonic f. Compute the trace on all
    # r components as a sum of integers, including polynomial junk factors.
    rng = Random(601)
    count = zeros = 0
    for r in range(2, 9):
        roots = [2*i-r-1 for i in range(r)]
        extra = [4, -1, 2][:min(3, r)]
        base = mult([3], extra)
        polys = []
        for i in range(r):
            b = base
            for j, x in enumerate(roots):
                if j != i:
                    b = mult(b, [-x, 1])
            tau = translate(b, roots[i])[0]
            assert tau != 0
            polys.append((b, tau))
        values = [rng.randrange(-100, 101) for _ in roots]
        for s in range(2, 7):
            H = [0]*(4*s*r+1)
            for i, (b, tau) in enumerate(polys):
                diff = b[:]
                diff[0] -= tau
                term = power(b, s)
                for j in range(s):
                    c = values[i]*(-1)**j*comb(s+j-1, j)*tau**(s-1-j)
                    for k, z in enumerate(term):
                        H[k] += c*z
                    term = mult(term, diff)
                for j, x in enumerate(roots):
                    if j != i:
                        assert translate(power(b, s), x)[:s] == [0]*s
                        zeros += 1
            for j, x in enumerate(roots):
                tau = polys[j][1]
                assert translate(H, x)[:s] == [tau**(2*s-1)*values[j]]+[0]*(s-1)
                count += 1
    print("trace jets", count, "off-diagonal vanishings", zeros)


def check_packets():
    # Full (9) in the split residue field. Use the actual Fourier samples,
    # including rescaling of each order, not a basis of rational blocks.
    p, gen = 257, 3
    count = 0
    for M in (2, 4, 8, 16):
        nodes = [pow(gen, 256*i//M, p) for i in range(M)]
        assert len(set(nodes)) == M
        for nu in range(1, 6):
            N = M*nu
            def phi(t):
                return [[comb(j, h)*pow(t*w, j, p) % p for j in range(N)]
                        for w in nodes for h in range(nu)]
            def product(x, y):
                yt = list(zip(*y))
                return [[sum(a*b for a, b in zip(row, col)) % p for col in yt]
                        for row in x]
            A = phi(1)
            aux = [row + [int(i == j) for j in range(N)] for i, row in enumerate(A)]
            for j in range(N):
                i = next(i for i in range(j, N) if aux[i][j])
                aux[j], aux[i] = aux[i], aux[j]
                u = pow(aux[j][j], -1, p)
                aux[j] = [c*u % p for c in aux[j]]
                for i in range(N):
                    if i != j:
                        c = aux[i][j]
                        aux[i] = [(x-c*y) % p for x, y in zip(aux[i], aux[j])]
            inv = [row[N:] for row in aux]
            for t in (1, 2, 5, 19, 256):
                plus = product([[x*pow(t, j, p) % p for j, x in enumerate(row)]
                                for row in A], inv)
                minus = product([[x*pow(t, N-1-j, p) % p for j, x in enumerate(row)]
                                 for row in A], inv)
                assert product(plus, A) == phi(t)
                assert product(minus, phi(t)) == [
                    [x*pow(t, N-1, p) % p for x in row] for row in A]
                count += 1
    print("split Fourier matrix pairs", count)


if __name__ == "__main__":
    check_fourier()
    check_horizontal()
    check_trace()
    check_packets()
