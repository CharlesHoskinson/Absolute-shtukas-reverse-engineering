"""Direct matrix products for a fresh auxiliary index and two failures."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import gcd, lcm
from functools import reduce

def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]

def height(a):
    # Exponential of projective max-entry height over the rationals.
    entries = [Q(x) for r in a for x in r]
    den = lcm(*(x.denominator for x in entries))
    nums = [abs(int(x*den)) for x in entries]
    return max(nums)//reduce(gcd,nums)

def fresh(a,p,t):
    u = range(len(a))
    i = range(len(p))
    pairs = list(product(u,i))
    old = [[a[v][x] if h == k else 0 for x,k in pairs] for v,h in pairs]
    perm = [[int(h == k and v == p[k][x]) for x,k in pairs] for v,h in pairs]
    gate = [[t[v][h][k] if v == x else 0 for x,k in pairs] for v,h in pairs]
    result = mm(gate,mm(perm,old))
    if all(t[p[k][x]] == t[x] for x,k in pairs):
        for x,k in pairs:
            for v,h in pairs:
                assert result[p[k][v]*len(i)+h][x*len(i)+k] == t[v][h][k]*a[v][x]
        expected = sorted(t[v][h][k]*a[v][x] for v,h in pairs for x,k in pairs)
        assert sorted(z for row in result for z in row) == expected
    return result

def main():
    a = [[1,Q(3,5),-7],[0,2,Q(1,3)],[4,1,1]]
    t = [[Q(1,2),3],[2,-1]]
    for p in product(permutations(range(3)),repeat=2):
        b = fresh(a,p,[t]*3)
        assert height(b) == height(a)*height(t)
    # Fixed fibres. The second translation uses a different denominator.
    b = fresh(a,[(0,1,2),(1,0,2)],[[[1,s],[0,1]] for s in [Q(2,3),Q(2,3),Q(-1,7)]])
    assert height(b) >= height(a)
    # Losing control preservation lets determinant-one gates erase the old cost.
    d = [[2,0],[0,Q(1,2)]]
    inv = [[Q(1,2),0],[0,2]]
    erased = fresh(d,[(0,1),(1,0)],[inv,d])
    assert height(d) == 4 and height(erased) == 1
    # Reuse cancels. Fresh copies with the very same two gates multiply costs.
    assert height(mm(d,inv)) == 1
    assert height(fresh(d,[(0,1),(0,1)],[inv,inv])) == 16
    print('Exact product, fixed fibres, changing-control and reuse examples verified.')

if __name__ == '__main__':
    main()
