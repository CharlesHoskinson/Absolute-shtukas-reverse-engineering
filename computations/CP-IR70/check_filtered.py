"""Fixed-rank q-Witt incidence and filtered Frobenius recursion. Python 3.12."""
from functools import lru_cache
from random import Random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "CP-IR55"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "CP-IR62"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "CP-IR65"))

from check_qwitt import q_power, phi
from check_planes import power_ring
from check_slopes import image_length


def eliminate(rows, images, p, height, modulus):
    # Simultaneously apply invertible row operations to generators
    # and their images. Separate image pivots through p^(height-1).
    rows = [list(row) for row in rows]
    images = [list(row) for row in images]
    start = 0
    for level in range(height):
        divisor = p**level
        while start < len(rows):
            pivot = next(((i, a) for i in range(start, len(rows))
                          for a, x in enumerate(images[i]) if x % (p*divisor)), None)
            if pivot is None:
                break
            i, a = pivot
            for array in (rows, images):
                array[start], array[i] = array[i], array[start]
            z = pow(images[start][a]//divisor, -1, modulus)
            for array in (rows, images):
                array[start] = [x*z % modulus for x in array[start]]
            for i in range(start+1, len(rows)):
                t = images[i][a]//divisor
                if t:
                    for array in (rows, images):
                        array[i] = [(x-t*y) % modulus
                                    for x, y in zip(array[i], array[start])]
            start += 1
    return rows[:start], rows[start:]


def example(p, ell, depth, e, u, n, r, j, chart, long=False):
    # U = Z_p[zeta_(ell^depth)] when depth>0 and p primitive modulo
    # ell^depth, U = Z_p otherwise. C = U[pi], pi^e=p(1+u*pi).
    f = phi(ell, depth)
    assert f == 1 or len({pow(p, a, ell**depth) for a in range(f)}) == f
    c = int(e > 1)
    while e > 1 and p**c*(p-1) < e*(c*(p-1)+1):
        c += 1
    precision = j+c+3
    mod = p**precision
    power = power_ring(p, e, u, mod)
    d = n-r
    qcoeff = [[tuple(-x for x in chart[t][s]) if s < r else
               (int(s-r == t),)+(0,)*(f*e-1) for s in range(n)] for t in range(d)]

    @lru_cache(maxsize=None)
    def basis(s, a, b):
        # Projection of zeta^a*pi^b in coordinate s to C^n/W.
        out = [0]*(f*e*d)
        for t in range(d):
            for i, x in enumerate(qcoeff[t][s]):
                if not x:
                    continue
                ib, ia = divmod(i, f)
                for z, sign in q_power(ell, depth, ia+a):
                    for y, v in enumerate(power(ib+b)):
                        out[(t*e+y)*f+z] += sign*v*x
        return tuple(x % mod for x in out)

    if not long:
        # Project the actual q-Witt generator ghosts into C^n/W,
        # without the memory recursion or any filtered-plane argument.
        full = d*e*f*p**j
        directs = []
        for i in range(j+1):
            for q in range(phi(p, i)):
                for s in range(n):
                    for a in range(f):
                        for b in range(e):
                            row = [0]*full
                            for h in range(i+1):
                                shift = p**(h-1) if h else 0
                                v = p**(i-h)
                                coeff = basis(s, a*v, b*v)
                                for z, sign in q_power(p, h, q):
                                    off = (shift+z)*d*e*f
                                    for pos, x in enumerate(coeff):
                                        row[off+pos] += sign*x*p**(j-i)
                            directs.append(row)
        direct = d*e*f*(p**j-1)//(p-1)-j*full+image_length(directs, p, j)
        descends = all(x % p**j == 0 for line in chart for entry in line
                       for x in entry[1:])
        assert (direct == 0) == descends

    # Store p^a Lambda_a. The evaluation matrix is p^c times Pi g_0.
    positions = [(-1, 0, s, a) for s in range(n) for a in range(f)]
    positions += [(l, b, s, a) for l in range(c) for b in range(1, e)
                  for s in range(n) for a in range(f)]
    size = len(positions)
    index = {x: i for i, x in enumerate(positions)}
    projection = []
    shifts = []
    for l, b, s, a in positions:
        k = max(0, l)
        projection.append([p**(c-k)*x % mod for x in basis(s, a*p**k, b*p**k)])
        if l < 0:
            shifts.append([(index[-1, 0, s, z], sign)
                           for z, sign in q_power(ell, depth, p*a)])
        elif l+1 < c:
            shifts.append([(index[l+1, b, s, a], p)])
        else:
            shifts.append([])

    def fresh(level):
        return [[p**level*int(i == t) for t in range(size)]
                for i, key in enumerate(positions) if key[0] <= 0]

    def project(x):
        row = [0]*(f*e*d)
        for i, v in enumerate(x):
            if v:
                for t, y in enumerate(projection[i]):
                    row[t] += v*y
        return [v % mod for v in row]

    def shifted(x):
        row = [0]*size
        for i, v in enumerate(x):
            if v:
                for t, y in shifts[i]:
                    row[t] += v*y
        return [v % mod for v in row]

    rows = fresh(0)
    deltas = []
    for level in range(j+1):
        ims = [project(x) for x in rows]
        # The image contains p^(level+c) times the whole target by
        # the fresh position, hence reduction at one more power sees
        # exactly the condition Pi g_0(z) in p times the image.
        deltas.append(image_length(ims, p, level+c))
        if level == j:
            break
        pivots, others = eliminate(rows, ims, p, level+c+1, mod)
        nxt = fresh(level+1)
        nxt.extend(shifted(x) for x in others)
        nxt.extend(shifted([p*y for y in x]) for x in pivots)
        rows, _ = eliminate(nxt, nxt, p, precision, mod)

    assert all(x <= y for x, y in zip(deltas, deltas[1:]))
    predicted = sum(phi(p, j-a)*x for a, x in enumerate(deltas))
    if not long:
        assert direct == predicted, (p, ell, depth, e, u, n, r, j, chart,
                                     direct, predicted, deltas)
    if e == 1 and r == 1:
        xs = [(1,)+(0,)*(f-1)]+[line[0] for line in chart]
        k = [image_length(xs, p, level) for level in range(j+1)]
        assert all(delta == f*(a-max(i for i, x in enumerate(k) if x <= a))
                   for a, delta in enumerate(deltas))
    return deltas


def main():
    rng = Random(20261212)
    total = lines = ramified = wild = 0
    bases = [(2, 2, 0), (3, 2, 0), (5, 2, 0), (2, 3, 1),
             (3, 2, 2), (5, 3, 1), (2, 5, 1), (3, 5, 1)]
    for p, ell, depth in bases:
        f = phi(ell, depth)
        for e in range(1, 5):
            for u in ([0] if e == 1 else [0, 1]):
                for n, r in ((2, 1), (3, 1), (3, 2), (4, 2)):
                    for j in range(1, 5):
                        if e*f*(n-r)*p**j > 70:
                            continue
                        for trial in range(3):
                            chart = [[tuple(rng.randint(-6, 6)*p**(trial if i else 0)
                                            for i in range(e*f)) for _ in range(r)]
                                     for _ in range(n-r)]
                            example(p, ell, depth, e, u, n, r, j, chart)
                            total += 1
                            lines += int(e == 1 and r == 1)
                            ramified += int(e > 1)
                            wild += int(e % p == 0)
    print(total, 'direct projected ghost vs fixed-size recursion tests')
    print(lines, 'unramified line formulas,', ramified, 'ramified,', wild, 'wild')
    y = (0, 1, 0, 0)
    pi = (0, 0, 1, 0)
    zero = (0, 0, 0, 0)
    for u in (0, 1):
        ds = example(2, 3, 1, 2, u, 4, 2, 24,
                     [[y, zero], [zero, pi]], long=True)
        assert all(ds[i+2]-ds[i] == 2 for i in range(6, 23))
        print('mixed example', u, ds)
    ds = example(2, 5, 1, 1, 0, 4, 1, 40,
                 [[(0, 1, 0, 0)], [(0, 0, 4, 0)], [(0, 0, 0, 32)]], long=True)
    assert all(ds[i+4]-ds[i] == 12 for i in range(16, 37))
    print('degree-four line', ds)


if __name__ == '__main__':
    main()
