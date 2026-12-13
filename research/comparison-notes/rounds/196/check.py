"""Finite controls for the square-root series and the divisor argument."""
from fractions import Fraction as F
from math import factorial,gcd,isqrt,prod
from sympy import cyclotomic_poly, divisors, factorint, n_order, totient
from sympy.abc import x

def rad(n):
    return prod(factorint(n))

def v2(k):
    return (k&-k).bit_length()-1

def odd_core(n):
    return prod(p for p,e in factorint(n).items() if e%2 and p!=2)

for r in range(3,76):
    if rad(r)!=r:continue
    f=cyclotomic_poly(r,x,polys=True)
    h=f.degree()//2
    cs=[F(1)]
    for j in range(1,h+1):
        cs.append((F(int(f.nth(j)))-sum(cs[k]*cs[j-k] for k in range(1,j)))/2)
        assert cs[j].denominator==2**(j+v2(factorial(j)))
    X=3**(3*h+2)
    P=sum(c*X**(h-i) for i,c in enumerate(cs))
    assert P.denominator==cs[-1].denominator
    v=int(f.eval(X))
    err=F(4*3**h,X)
    assert err < F(1,4**h) and (P-err)**2 < v < (P+err)**2
    assert isqrt(v)**2!=v

def assign(n):
    large=[d for d in divisors(n) if d*d>=n]
    used=set()
    dropped=[]
    for d in large:
        bad=[p**e for p,e in factorint(d).items() if p>3 and n_order(3,p)==d//p**e]
        assert len(bad)<=1
        if bad:
            a=bad[0]
            if max(factorint(a).values())<3:
                dropped.append(a)
                continue
            assert a**2>d and a>=5**3
            used.add(a)
        else:
            used.add(d)
    assert len(dropped)==len(set(dropped))<=len(factorint(n))
    assert 2*len(used)+len(dropped)>=len(large)
    for d in used:
        r=rad(d)
        assert d**4>=n
        assert (r==2 and d>=4) or d//r>=3*(int(totient(r))//2)+2
        for p,e in factorint(d).items():
            assert p<=3 or n_order(3,p)!=d//p**e
    return used

for n in [2**a for a in range(8,20)]+[3**a for a in range(7,13)]+[6**7,30**6,210**6,5*11**10,2*13**10,3*13**10,3**7*13**7]:
    assert n>=16*rad(n)**4
    assign(n)
# A prime of the wrong order in Phi_55(3), and a lifted parity loss.
assert int(cyclotomic_poly(55,x).subs(x,3))%11==0 and n_order(3,11)==5
assert (3**5-1)%121==0 and (3**5-1)%1331!=0
assert (3**3-1)%13==0 and (3**3-1)%169!=0
assert factorint(3**39-1)[13]==2
assert 13 not in factorint(odd_core(3**39-1))
# Exact checks of one prime per available order and of loss against rad(n).
for n in range(2,81):
    primes={}
    for d in divisors(n):
        if d<3:continue
        value=int(cyclotomic_poly(d,x).subs(x,3))
        for p,e in factorint(value).items():
            if p>3 and e%2 and n_order(3,p)==d:
                primes[d]=p
                break
    assert len(set(primes.values()))==len(primes)
    assert (rad(n)*odd_core(3**n-1))%prod(primes.values())==0
print('Series denominators, exact error enclosures, order assignment and parity controls checked.')
# The involution for n=16*M^3. Check the logarithmic inequalities as products.
from itertools import product
for primes in [(),(3,),(5,7),(3,5,7,11),(3,5,7,11,13,17),(17,97)]:
    M=prod(primes)
    n=16*M**3
    all_weight=selected=retained=1
    rejected=0
    for es in product(range(4),repeat=len(primes)):
        def value(exps):
            return 16*prod(p**e for p,e in zip(primes,exps))
        d=value(es)
        other=value([(0,3,2,1)[e] for e in es])
        r=rad(d)
        assert d*other==16*rad(d)**2*rad(other)**2
        assert (d>=other)==(d>=4*r*r)
        all_weight*=d
        if d<4*r*r:continue
        selected*=d
        if any(p>3 and e and n_order(3,p)==d//p**e for p,e in zip(primes,es)):
            rejected+=1
        else:
            retained*=d
    assert selected**2>=all_weight and rejected<=3*len(primes)
    assert (retained*n**(3*len(primes)))**2>=all_weight
    assert all_weight**2==(256*M**3)**(4**len(primes))
print('Weighted involution and imprimitive-order loss checked.')
