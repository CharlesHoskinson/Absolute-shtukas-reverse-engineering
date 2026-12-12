"""Integer and rational checks for the width and difference-grid arguments."""
from itertools import combinations, permutations, product
from collections import defaultdict
from fractions import Fraction as F
from math import prod, gcd, factorial, isqrt

def sign(s):
    return (-1)**sum(a>b for i,a in enumerate(s) for b in s[i+1:])

def grid(Q,A,t,d,rho,i,sgn):
    N=A+1
    assert gcd(N,Q)==1 and 2*(2*d-2)*t<N
    assert sgn*pow(2,A,Q**d)%Q**d==1
    J=[i+t*l for l in range(1-d,d)]
    assert min(J)>0 and max(J)<N
    assert len({r*pow(2,j,Q)%Q for j,r in zip(J,rho)})==1
    assert all(0<r<Q and gcd(r,Q)==1 for r in rho)
    C={}
    for s in permutations(range(d)):
        word=tuple(a-b+d-1 for a,b in enumerate(s))
        assert sum(J[x] for x in word)==d*i
        C[word]=sign(s)
    assert len(C)==factorial(d) and C[(d-1,)*d]==1
    for a,b in combinations(range(d),2):
        marginal=defaultdict(int)
        for word,c in C.items():
            marginal[tuple(x for j,x in enumerate(word) if j not in (a,b))]+=c
        assert not any(marginal.values())
    det=sum(c*prod(rho[x] for x in word) for word,c in C.items())
    assert abs(det)==Q**(d-1)
    assert det**2<=d**d*max(rho)**(2*d)
    return det

A=9*158*317**3
assert 433**4<=A
rho=[105,99,39,73,96,9,90]
assert all((r%3!=0)==(j==3) for j,r in enumerate(rho))
det=grid(317,A,72,4,rho,217,-1)
assert det==-317**3
print('Negative z, Q=317, center 217, step 72, determinant',det)
for d,t in product(range(2,8),[3,5,9]):
    B=2**t
    Q=B**d-1
    A=t*d*Q**(d-1)
    rho=[B**((-l)%d) for l in range(1-d,d)]
    assert all((r%2!=0)==(i==d-1) for i,r in enumerate(rho))
    grid(Q,A,t,d,rho,t*d,1)
print('18 sharp grids, sizes 2 through 7, every ordered two-slot marginal verified')

# Check the r-slot carry threshold by enumerating sums, including wraparound.
count=0
for N in range(3,16):
    for e in range(-N,N+1):
        for r in (2,3,4):
            J=[j for j in range(N) if (e*j)%N*r<N]
            if len(J)<2:
                continue
            sums={}
            for word in product(J,repeat=r):
                v=sum((-((j*e)%N)) for j in word)
                assert sums.setdefault(sum(word)%N,v)==v
                count+=1
print(count,'narrow r-slot completions with identical normalized exponents in each fiber')
# Equality W=1/2 fails. k=r=2, N=2, z=10, Q=3, f=0, rho=1.
assert 10%9==1 and F(1)-F(1,10)==F(9,10)
assert 3**2>3*2
print('Boundary control: 00 minus 11 gives 9/10, so deleting widths at equality would give 9 <= 6')

for t in (40,48,56):
    q=3
    Q=2**t+1
    A=t*Q**(q-1)
    Y=isqrt(isqrt(A))
    assert (-pow(2,A,Q**q))%Q**q==1
    assert (Y//(2*t))**2>=Y and q*Y<A and pow(2,2*t,Q)==1
    assert gcd(A+1,Q)==1
    print('Constant corrections, t',t,'mask size',Y//(2*t),'all products determined by ordinary sum')

# Enumerate one complete period, not the exponentially long index interval.
for t in (11,15,21,35):
    Q=2**t+1
    A=t*Q**9
    Y=isqrt(isqrt(A))
    assert Y>=Q**2 and 10*Y<A and (-pow(2,A,Q**10))%Q**10==1
    pairs={(j,pow(2,-j,Q)) for j in range(2*t) if pow(2,-j,Q)<=isqrt(Q)}
    assert pairs=={((-h)%(2*t),2**h) for h in range((t+1)//2)}
    for r in (2,3,4):
        products={}
        for xs in product(pairs,repeat=r):
            key=sum(j for j,_ in xs)%(2*t)
            v=prod(y for _,y in xs)
            assert products.setdefault(key,v)==v
    # Beyond the certified range, t>=11 gives a carry already at r=5.
    assert 5*((t-1)//2)>=2*t
    print('Whole residue-one class, t',t,'period',2*t,'corrections',len(pairs),'no product change through r=4')
    h=[(t-1)//2]*4+[2]
    word=[2*t-x for x in h]
    word[0]+=2*t
    assert sum(word)==10*t and max(word)<=Y
    assert all((j%(2*t),2**x) in pairs for j,x in zip(word,h))
    assert prod(2**x for x in h)-1==2**(2*t)-1
print('At r=k=5 all four cases have an explicit nonzero norm-two witness.')
