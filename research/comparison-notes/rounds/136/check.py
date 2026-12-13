"""Integer examples of the simultaneous minor and the shift valuation loss."""
from fractions import Fraction
from itertools import permutations, product
from math import prod

def det(a):
    n = len(a)
    assert all(len(row) == n for row in a)
    return sum((-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:]) *
               prod(row[i] for row,i in zip(a,p)) for p in permutations(range(n)))

# The omitted helper is a nonintegral multiple of a basis helper at 3.
target, basis, omitted = (1,9),(3,0),(1,0)
assert tuple(Fraction(x,3) for x in basis) == omitted
assert all((x-y)%9 == 0 for x,y in zip(target,omitted))
assert det([target,basis]) != 0 and det([target,basis])%9 == 0
assert det([omitted,basis]) == 0

# Use unipotent 2 by 2 matrices with top-right entry t = C*y.
# Shifts agree modulo ell^2 and matrices modulo ell^3.
primes = (2,5,11,13,17)
C = prod(primes)
def v(y):
    return (1,C*y)
def u(y):
    return (*v(y),-y,-C*y*y)

labels = [p*p for p in primes]
w = (0,0,*v(0))
for y in [0]+labels:
    assert sum(a*b for a,b in zip(u(y),(0,1,C,0))) == 0
x,z = labels[:2]
# Inside the helper span despite distinct labels.
assert tuple(Fraction(z*a-x*b,z-x) for a,b in zip(v(x),v(z))) == v(0)
rows = [u(0),u(x),u(z)]
delta = det(rows+[w])
assert delta != 0
for p,y in zip(primes,labels):
    assert (C*y)%(p**3) == 0 and y%(p**2) == 0
    assert det(rows+[u(y)]) == 0
    assert (delta*y)%(p**3) == 0
assert delta%(11**3) != 0  # dropping the shift factor fails

# Avoid all collisions by testing a bounded coefficient grid.
points = [(0,0),(0,1),(1,1),(2,0)]
def values(a,b):
    return {a*x+b*y for x,y in points}
assert len(values(1,0)) < len(points)
assert any(len(values(a,b)) == len(points) for a,b in product(range(len(points)**2+1),repeat=2))
signs = list(product((-1,1),repeat=4))
for v in product(range(-2,3),repeat=4):
    if not any(v):
        continue
    enc = [sum(a*b for a,b in zip(row,v)) for row in signs]
    second = sum(a*a for a in v)
    assert sum(x*x for x in enc) == len(signs)*second
    assert sum(x**4 for x in enc) <= 3*len(signs)*second**2
    assert 3*sum(x!=0 for x in enc) >= len(signs)
print('Verified sign support, dependent helper, inside-span recovery, valuation loss and separating projection.')
