"""Integer controls with arbitrary cofactor bound B and index bound J."""
from math import prod
from sympy import divisors, factorint, n_order, totient

def averages(n):
    ds = divisors(n)
    phi = {d: int(totient(d)) for d in ds}
    assert sum(phi.values()) == n
    for q,e in factorint(n).items():
        for r in range(1,e+1):
            t = q**r
            event = [d for d in ds if (n//d)%t == 0]
            assert t*sum(phi[d] for d in event) == n
            assert t*sum(event) <= sum(ds)

def split(a,n,B,J):
    fac = factorint(a**n-1)
    rep = (a**n-1)//prod(fac)
    small,low,keep,lift = 1,1,1,1
    slots = {}
    for p,e in fac.items():
        if p==2:
            lift *= 2**(e-1)
            continue
        d = int(n_order(a,p))
        j = (p-1)//d
        assert d*j == p-1 and n%d == 0
        h = 1
        while pow(a,d,p**(h+1)) == 1:
            h += 1
        assert pow(a,p-1,p**h)==1 and pow(a,p-1,p**(h+1))!=1
        assert e == h + factorint(n).get(p,0)
        lift *= p**(e-h)
        if n//d > B:
            small *= p**(h-1)
        elif j <= J:
            slots.setdefault(d,set()).add(j)
            low *= p**(h-1)
        else:
            keep *= p**(h-1)
    assert all(len(js)<=J for js in slots.values())
    assert rep == small*low*keep*lift
    return small,low,keep,lift

for n in [1,2,3,12,64,81,360,2310,720720]:
    averages(n)
for a in (2,3,5,7,10):
    for n in range(1,33):
        split(a,n,3,2)
assert split(3,5,1,1)[2] == 11
assert split(3,5,1,2)[1] == 11
assert split(3,10,1,1)[0] == 11
assert split(3,55,11,1)[3] % 11 == 0
print("Order 5 at 11 moves between all three classes. At exponent 55 lifting adds a separate factor of 11.")
