"""Exact homogeneous q-Witt and divided-power checks, Python 3.12."""
from functools import lru_cache
from math import comb, factorial, gcd
from collections import Counter
from pathlib import Path
import sys

for num in (55, 62):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / f"CP-IR{num}"))
from check_qwitt import direct_matrix, direct_smith, phi, q_power
from check_slopes import image_length


@lru_cache(maxsize=None)
def comp(k, r):
    if r == 1:
        return [(k,)]
    return [(a,)+rest for a in range(k+1) for rest in comp(k-a, r-1)]


def val(p, a):
    s = 0
    assert a
    while a % p == 0:
        s += 1
        a //= p
    return s


def power_ring(p, e, u, mod):
    # pi^e = p(1+u*pi), with u=0 in degree one.
    @lru_cache(maxsize=None)
    def power(m):
        if m < e:
            return tuple(int(i == m) for i in range(e))
        a = power(m-e)
        if not u:
            return tuple(p*x % mod for x in a)
        b = power(m-e+1)
        return tuple(p*(x+u*y) % mod for x, y in zip(a, b))
    return power


def homogeneous(p, e, u, j, h, b, r):
    # Build true V/Teich basis ghosts, then solve triangularly for F and
    # q^(p^j)-1 without using a common monomial coefficient block.
    k = j+h
    mod = p**(h+k)
    power = power_ring(p, e, u, mod)
    weight = b*p**k
    level = [[(i, a, c, alpha) for a in range(phi(p, i))
              for c in range(e) for alpha in comp(weight//p**i, r)]
             for i in range(k+1)]
    labels = sum(level, [])
    index = {x: i for i, x in enumerate(labels)}
    receiving = sum(len(t) for t in level[:j+1])

    def add(layers, i, a, c, alpha, scale, highest):
        for low in range(min(i, highest)+1):
            mul = p**(i-low)
            exp = tuple(x*mul for x in alpha)
            for z, sign in q_power(p, low, a):
                for t, v in enumerate(power(c*mul)):
                    if v:
                        layers[low][(low, z, t, exp)] += scale*sign*v % mod

    def solve(layers, target):
        col = [0]*sum(len(t) for t in level[:target+1])
        for low in range(target, -1, -1):
            for lab, x in list(layers[low].items()):
                rem, scale = x % mod, p**(target-low)
                assert rem % scale == 0
                t = rem // scale
                col[index[lab]] = t % p**h
                if t and low:
                    add(layers, *lab, -t*scale, low-1)
        return col

    f_matrix = []
    a_matrix = []
    for lab in labels:
        i, a, c, alpha = lab
        scale = p**(k-i)
        if i > j:
            layers = [Counter() for _ in range(k+1)]
            add(layers, *lab, scale, j)
            f_matrix.append(solve(layers, j))
            layers = [Counter() for _ in range(k+1)]
            add(layers, *lab, -scale, k)
            add(layers, i, a+p**j, c, alpha, scale, k)
            a_matrix.append(solve(layers, k))

    odd = h*receiving-image_length(f_matrix, p, h)
    even = h*(len(labels)-receiving)-image_length(a_matrix, p, h)
    odd_pred = even_pred = 0
    for alpha in comp(weight, r):
        s = min(val(p, a) for a in alpha if a)
        l = min(s, j)
        t = min(s, k)-l
        cell = 0
        if t:
            cell = sum(x*y for x, y in direct_smith(p, e, u, l, t).items())
        odd_pred += cell+(h-t)*e*p**l
        even_pred += cell
    assert (odd, even) == (odd_pred, even_pred)
    diff = h*receiving-e*p**j*sum(comb(b*p**(h-i)+r-1, r-1) for i in range(1, h+1))
    assert odd-even == diff

    # Independent formula for the modification with Smith exponents 1,...,r.
    charge = 0
    for alpha in comp(weight, r):
        l = min(k, *(val(p, a) for a in alpha if a))
        s = sum((i+1)*a for i, a in enumerate(alpha))//p**l
        charge += s*sum(phi(p, i)*p**(l-i) for i in range(l+1))
    predicted = sum(phi(p, i)*comb(weight//p**i+r-1, r) for i in range(k+1))
    assert charge == predicted*r*(r+1)//2
    return odd, even


def divided(p, e, u, k, r):
    count = 0
    for alpha in comp(k, r):
        h = min(val(p, a) for a in alpha if a)
        if not h:
            continue
        mod = p**h
        power = power_ring(p, e, u, mod)
        # Expand all coordinate divided powers over the chosen Z_p basis.
        # Store a product c*pi^b by its pair (c,b) before reducing pi.
        terms = {(1, 0)}
        for a in alpha:
            subterms = set()
            for xs in comp(a, e):
                c = factorial(a)
                for x in xs:
                    c //= factorial(x)
                if c % mod:
                    subterms.add((c % mod, sum(i*x for i, x in enumerate(xs))))
            terms = {(v*c % mod, b0+b) for v, b0 in terms for c, b in subterms
                     if v*c % mod}
        rows = [tuple(c*x % mod for x in power(b)) for c, b in terms]
        images = [[col.get(i, 0) for i in range(e)]
                  for col in direct_matrix(p, e, u, 0, h)]
        # Same lengths and same joint span force equality of the subgroups.
        assert (image_length(rows, p, h) == image_length(images, p, h)
                == image_length(rows+images, p, h))
        count += 1
    return count


def main():
    blocks = different = masks = 0
    for p in (2, 3, 5, 7):
        for e in range(1, 6):
            for u in ([0] if e == 1 else [0, 1]):
                for r in (1, 2, 3):
                    for k in range(p, 13, p):
                        masks += divided(p, e, u, k, r)
                    for j in range(3):
                        for h in (1, 2):
                            for b in (1, 2):
                                w = b*p**(j+h)
                                size = e*sum(phi(p, i)*comb(w//p**i+r-1, r-1)
                                             for i in range(j+h+1))
                                if size > 90:
                                    continue
                                a, c = homogeneous(p, e, u, j, h, b, r)
                                blocks += 1
                                different += int(a != c)
    print(blocks, 'homogeneous matrix triples,', different, 'unequal Tor lengths')
    print(masks, 'divided-power coefficient/Frobenius subgroup comparisons')
    for args in [(2, 2, 1, 1, 1, 1, 2), (3, 1, 0, 0, 2, 1, 3)]:
        print(args, homogeneous(*args))
    for n in range(1, 100):
        for m in range(1, 101-n):
            assert comb(n+m, n)*gcd(n, m) % (n+m) == 0
        for k in range(1, 160//n+1):
            assert factorial(k*n)**2 % (factorial(n)**(2*k)*factorial(k)*k) == 0


def fourth_moment():
    # The nonconstant cyclic autocorrelations are sums of powers of rho.
    # An element of Z[rho] is a+b*rho, with norm a*a-a*b+b*b.
    checked = 0
    units = ((1, 0), (0, 1), (-1, -1))
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        for a in range(1, p):
            for b in range(1, p):
                if a == b:
                    continue
                ac = [[0, 0] for _ in range(p)]
                for i, t in enumerate((0, a, b)):
                    for j, u in enumerate((0, a, b)):
                        x, y = units[(i-j) % 3]
                        ac[(t-u) % p][0] += x
                        ac[(t-u) % p][1] += y
                assert ac[0] == [3, 0]
                assert sum(x*x-x*y+y*y for x, y in ac) >= 15
                checked += 1
    print(checked, 'three-slice fourth moments')


if __name__ == '__main__':
    main()
    fourth_moment()
