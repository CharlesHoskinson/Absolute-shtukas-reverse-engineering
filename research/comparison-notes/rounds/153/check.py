"""Check exponent margins exactly and fraction spacing on small moduli."""
from fractions import Fraction as F
from math import gcd

r, d = F(3, 7), F(1, 100000)
e = 8*d
lo, hi = r-2*d, r+2*d
assert 2*hi-e < 2*r-d
assert (4*lo-1)/6 > F('.079') > F(1,17)+e
dust = F('.011')
assert e*(sum(range(2,17))+F(17,16)) < dust
assert hi+dust < 1
for n in range(3,16):
    assert n*(lo-dust)/2 > F('.591')
assert (lo-dust)/3 > F('.139') and F(1,5)+2*e < F('.201')
assert 5*F('.139') > F('.591') and 2*F('.201') < F('.56')
assert (lo-dust)/2 > F('.208') and hi < F('.43')
assert 1-hi-dust > F('.56') and 1-lo+240*e < F('.591')
assert 3*F('.208') > F('.591') and F('.43') < F('.56')
assert F('.139') > 5*e
assert F('.591')/2 < F('.296')
assert lo > F('.296')+dust

for q in range(1,65):
    classes = {}
    for x in range(1,30):
        for y in range(1,30):
            if gcd(x,y) == gcd(x*y,q) == 1:
                classes.setdefault(x*pow(y,-1,q)%q, []).append(F(x,y))
    for points in classes.values():
        points.sort()
        for a,b in zip(points,points[1:]):
            det = (b-a)*a.denominator*b.denominator
            assert det >= q and det % q == 0
# Equal cubes alone need not give the same residue.
assert pow(2,3,7) == pow(1,3,7) and (2-1)%7
print('Exponent margins and reduced-fraction separation checked.')
