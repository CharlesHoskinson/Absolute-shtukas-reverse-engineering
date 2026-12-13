"""Finite arithmetic behind the deletion estimates. No asymptotic assertions."""
from sympy import factorint,divisors,n_order,cyclotomic_poly
from fractions import Fraction as F
from math import prod,gcd,log
from itertools import combinations

def v(x,p):
    assert x>0
    e=0
    while x%p==0:
        x//=p
        e+=1
    return e

def test(n,plus):
    N=3**n+(1 if plus else -1)
    factors=factorint(N)
    odd=[int(p) for p in factors if p>2]
    orders={p:int(n_order(3,p)) for p in odd}
    for p,d in orders.items():
        assert 2*n%d==0 and (p-1)%d==0
        assert factors[p]<=v(3**d-1,p)+v(2*n,p)
        if plus:
            assert n%d!=0
    for t in divisors(n):
        if plus and t%2==0:
            continue
        m=n//t
        seen=set()
        split=1
        for e in divisors(t):
            d=e*(2 if plus else 1)
            block=int(cyclotomic_poly(d,3**m))
            split*=block
            prim=[p for p in odd if block%p==0 and orders[p]//gcd(orders[p],m)==d]
            assert not seen.intersection(prim)
            seen.update(prim)
            extra=block//prod(p**v(block,p) for p in prim)
            if d>2:
                assert d%extra==0
            else:
                assert extra==1<<v(block,2) and extra<=8*m
        assert split==N and seen==set(odd)
    for t in range(len(odd)+1):
        for E in combinations(odd,t):
            removed=prod(p**factors[p] for p in E)
            # Check the exact reconstruction at all integral prime cutoffs.
            for bound in [1,*odd]:
                chosen=prod(p**factors[p] for p in E if p>bound)
                low=prod(p**factors[p] for p in odd if p<=bound)
                residual=N//(chosen*low)
                assert residual*chosen*low==N and gcd(residual,removed)==1
            if n>=3:
                L=log(n)
                assert sum(min(L,log(p))*log(30*log(p)) for p in E)<=sum(log(p) for p in E)*log(30*L)+1e-7

for n in range(1,45):
    for sign in (False,True):
        test(n,sign)
# A repeated-prime example invalidates an unweighted loss of 10 log n.
p,q,a=101,103,3
n=2**a*p**4*q**3
assert n<p**8 and prod(2**(a+1)*p**i*q**j for i in range(5) for j in range(4))>n**10
for c in (0,1):
    for L in range(8,81):
        for b in (F(L,8)-c, L):
            for g in (F(0),F(1,20),F(3,40)):
                assert (1-8*g)*b-8*g*c<=b-g*L
print('Repeated factors defeat the unweighted charge. The gap inequality passed.')
# The plus factorization needs odd t, and a prime can occur imprimitive in another block.
assert prod(int(cyclotomic_poly(2*d,3)) for d in divisors(2))!=3**2+1
assert int(cyclotomic_poly(3,3))%13==0 and int(cyclotomic_poly(39,3))%13==0
print('Signed factorizations and all prime subsets verified through exponent 44.')
print('Controls catch even splitting on the plus side and double charging the prime 13.')
