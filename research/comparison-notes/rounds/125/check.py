"""Check the two counting constructions and the sharp integer tail constant."""
from fractions import Fraction
from math import prod
from sympy import factorint

def test(u, v, k, d, M, n=None):
    fac = factorint(u-v)
    Q = prod(p**(e//k) for p,e in fac.items())
    high = prod(p**e for p,e in fac.items() if e >= k)
    assert high <= Q**(2*k-1)
    assert u-v <= Q**k * prod(fac)**(k-1)
    support = {**factorint(u), **{p:-e for p,e in factorint(v).items()}}
    step = Fraction(2,k*d) if n is None else Fraction((2*n+k*d-1)//(k*d), n)
    N = 1//step
    assert 1-(N-1)*step >= step >= Fraction(2,k*d)
    boxes = {}
    for i in range(N):
        exps = [i*step*e for e in support.values()]
        bins = tuple(int(M*(x-x//1)) for x in exps)
        if n:
            assert all(x.denominator==1 for x in exps)
        w = prod(pow(p,x//1,Q) for p,x in zip(support,exps))%Q
        boxes.setdefault(bins,[]).append((i,w))
    R = Q*(d-1)*len(boxes)//N+1
    assert R<=Q and Q>1
    groups = {}
    for box,labels in boxes.items():
        for i,w in labels:
            for r in range(1,R+1):
                group = groups.setdefault((box,r*w%Q),set())
                assert i not in group
                group.add(i)
    assert max(map(len,groups.values()))>=d
    print(u,v,k,Q,len(boxes),R)

for k in range(2,20):
    assert 2*k-1 > (2*k-2)*((2*k-1)//k)
for args in [(3**10,1,2,5,2,10),(2**12,1,2,3,2,12),(7**27,1,4,3,2),(5**6,2**6,2,3,2),(5**36,2**36,3,4,2)]:
    test(*args)

# Exact comparison of normalized coordinates via their Nth powers.
# 2^17 and 3^10 allow nonzero rounding errors at both primes.
u,v,N=2**17,3**10,120
bins={}
for i in range(N):
    a,b=divmod(i*17,N)
    c,d=divmod(-i*10,N)
    t=Fraction(2)**a*Fraction(3)**c
    w=t**N*Fraction(v,u)**i
    assert w==Fraction(1,2**b*3**d)
    bins.setdefault((4*b//N,4*d//N),[]).append(w)
for group in bins.values():
    assert max(group)/min(group)<=6**(N//4)
group=sorted(max(bins.values(),key=len))
assert any(group[i+2]*100**N <= group[i]*110**N for i in range(len(group)-2))
print('Real coordinate ranges checked by rational powers')
