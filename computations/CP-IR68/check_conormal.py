"""Finite q-Witt conormals and unramified trace logarithms. Python 3.12."""
from collections import Counter
from math import gcd
from pathlib import Path
import sys

for num in (55, 62, 65,):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / f"CP-IR{num}"))
from check_qwitt import phi, q_power, direct_smith
from check_planes import val, power_ring
from check_slopes import image_length


def d_count(f, degrees):
    divisors = {d for t in degrees for d in range(1, t+1) if t % d == 0}
    return f*sum(sum(gcd(i, d) == 1 for i in range(1, d+1)) for d in divisors)


def modular_rank(p, f, m, degrees):
    # Test the obstruction after removing prime-to-p indices.
    # Normalized Fourier sums at a Teichmuller group isolate the
    # indices n congruent to v modulo p^(ft)-1 in dlog(1-a*pi^k).
    cols = list(range(p, m+1, p))
    rows = []
    for k in range(1, m//p+1):
        if k % p == 0:
            continue
        for t in degrees:
            period = p**(f*t)-1
            by_v = {}
            for i, b in enumerate(cols):
                if b % k == 0:
                    v = b//k % period
                    by_v.setdefault(v, [0]*len(cols))[i] = 1
            rows.extend(by_v.values())
    actual = len(cols)-image_length(rows, p, 1)
    assert actual == m//p**(d_count(f, degrees)+1)
    return int(bool(actual))


def calculation(p, e, u, j, mark, with_logs):
    # pi^e = p*(1+u*pi), u in {0,1}; u=0 in degree one.
    d = min(e-1+e*val(p, e), e if u else e*(2+val(p, e)))
    cutoff = d+mark
    h = max(1, (cutoff+e-1)//e)
    size = p**j*e
    power = power_ring(p, e, u, p**h)
    targets = [max(0, (cutoff-i % e+e-1)//e) for i in range(size)]
    quotient = []
    for i, depth in enumerate(targets):
        if depth < h:
            row = [0]*size
            row[i] = p**depth
            quotient.append(row)

    def add(row, r, a, scale, n):
        if n >= cutoff:
            return
        start = e*(p**(r-1) if r else 0)
        for q, sign in q_power(p, r, a):
            for i, x in enumerate(power(n)):
                row[start+e*q+i] += sign*x*scale

    # Actual V-Teich basis and differential, independent of the order formula.
    exact = []
    marked_logs = []
    for s in range(j+1):
        for a in range(phi(p, s)):
            for b in range(1, e):
                row = [0]*size
                for r in range(s+1):
                    add(row, r, a, b, b*p**(s-r)-1+mark)
                exact.append(row)
            if mark:
                row = [0]*size
                for r in range(s+1):
                    add(row, r, a, 1, 0)
                marked_logs.append(row)

    def defect(rows, height):
        return height*size-image_length(quotient+rows, p, height)

    A = [(d-b+e)//e for b in range(1, e+1)]
    for level in range(1, h+1):
        predicted = p**j*sum(max(0, min(level, A[b-1])-val(p, b))
                              for b in range(1, e))
        length = sum(min(t, level) for t in targets)
        assert defect(exact, level) == length-predicted
    diff = sum(min(A[b-1], val(p, b)) for b in range(1, e+1))
    assert defect(exact, h) == (diff+mark)*p**j
    if not mark and e*p**j <= 40:
        q = direct_smith(p, e, u, j, 1)[1]
        loss = p**j*(e-1)-q
        assert 0 <= p**j*((e-1)//p)-loss <= 32*e*p**j/(p*p)

    records = []
    if not with_logs:
        return records
    all_logs = {}
    for t in (1, 2, 3):
        period = p**t-1
        rows = []
        for s in range(j+1):
            for k in range(1, d+1):
                for a in range(phi(p, s)):
                    by_v = {}
                    for r in range(s+1):
                        fac = pow(p, -(s-r), period)
                        for n in range(1, d//k+1):
                            v = n*fac % period
                            row = by_v.setdefault(v, [0]*size)
                            add(row, r, a, -k, n*k-1+mark)
                    rows.extend(row for row in by_v.values() if any(row))
        all_logs[t] = rows

    for degrees in ((1,), (2,), (3,), (2, 3)):
        rows = exact+marked_logs+sum((all_logs[t] for t in degrees), [])
        D = d_count(1, degrees)
        m = e-mark
        low = phi(p, j)*(m//p**(D+1))
        high = p**j*sum(min(A[b-1], max(0, val(p, b)-D))
                        for b in range(1, m+1))
        actual = defect(rows, h)
        assert low <= actual <= high
        top_start = e*(p**(j-1) if j else 0)
        tops = [row[top_start:] for row in rows+quotient]
        assert size-top_start-image_length(tops, p, 1) == low
        records.append(((p, e, u, j, mark, degrees), low, actual, high))
    return records


def main():
    count = nonzero = 0
    for p in (2, 3, 5, 7):
        for f in (1, 2, 3):
            for m in (1, 8, 24, 50, 81, 127, 163, 257):
                for degrees in ((1,), (2,), (3,), (2, 3), (2, 4), (3, 4), (4, 6)):
                    nonzero += modular_rank(p, f, m, degrees)
                    count += 1
    print(count, 'mod-p Fourier matrices,', nonzero, 'with obstruction')
    diff = 0
    records = []
    for p in (2, 3, 5, 7):
        for e in range(1, 19):
            for u in ([0] if e == 1 else [0, 1]):
                for mark in (0, 1):
                    for j in range(3):
                        size = e*p**j
                        if size > 80:
                            continue
                        logs = ((j == 0 or size <= 30) and p <= 3
                                and (not u or e % p == 0))
                        records.extend(calculation(p, e, u, j, mark, logs))
                        diff += 1
    print(diff, 'integral exact-derivative image calculations')
    print(len(records), 'integral trace-log comparisons')
    print(Counter((a == b, b == c) for key, a, b, c in records))
    for k in ((2, 8, 0, 1, 0), (2, 16, 0, 0, 0), (2, 16, 1, 0, 1),
              (3, 9, 0, 1, 0)):
        print(k, [(key[-1], a, b, c) for key, a, b, c in records if key[:-1] == k])


if __name__ == '__main__':
    main()
