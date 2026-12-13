"""Exact algebra checks. The asymptotic valuation estimate is a paper argument."""
from math import prod, gcd
from fractions import Fraction
from sympy import Matrix, primerange

primes=list(primerange(2,500))
def val(x,p):
    assert x>0
    n=0
    while x%p==0:
        n+=1
        x//=p
    return n

def column(x,p):
    return val(x.numerator,p)-val(x.denominator,p)

def pivot(bases,reserved,local,k):
    aux=[p for p in primes if p not in reserved+[local]][:k-len(bases)]
    assert local not in reserved and all(column(a,local)==0 for a in bases)
    assert max(aux)<=primes[k]
    rows=reserved+aux
    cols=bases+aux
    mat=Matrix([[column(a,p) for a in cols] for p in rows])
    assert mat.det()==prod(column(a,p) for a,p in zip(bases,reserved))!=0
    assert any(column(a,p) for p in aux for a in bases)
    return mat

for k in range(4,17):
    a=prod(p**2 for p in primes[:35:2])
    b=prod(p**3 for p in primes[1:35:2])
    pivot([Fraction(a,b)],[3],499,k)
    pivot([a,b],[2,3],499,k)
# An auxiliary prime supported in the base can destroy independence
# if the only pivot is used up.
assert Matrix([[2,1],[0,0]]).det()==0
print('Independent valuation columns with overlapping auxiliary primes and negative valuations verified.')

for n in range(4,101,4):
    D=3**n
    for y in [5,7,11,35,5*7*11*13*17,5*17*29*41*53]:
        for m in range(1,65):
            j=y**m
            if j>=D:
                break
            if j%16!=1:
                continue
            A,B=(D-j)//2,(D+j)//2
            C,U=(B**3+A**3)//D,(B**3-A**3)//j
            assert 4*A*B==3**(2*n)-y**(2*m)
            assert 4*C==3*(3**(2*n-1)+y**(2*m))
            assert 4*U==3**(2*n+1)+y**(2*m)
            assert gcd(A*B*C*U,y)==1
            for p in primes[2:27]:
                if y%p==0:
                    continue
                w=val(A*B*C*U,p)
                cost=val(3**(2*n)-y**(2*m),p)
                cost+=sum(val(abs(3**(4*n+h)-y**(4*m)),p) for h in [-2,2])
                assert w<=cost
print('Cubic factorizations and prime-power majorants verified, including shifts with unrelated exponents.')
