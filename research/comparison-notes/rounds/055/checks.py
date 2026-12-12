"""Finite certificate for the two-power construction, plus falsification controls."""
from math import gcd,prod,isqrt,factorial,comb
def primes(n):
    a=bytearray([1])*(n+1)
    for i in range(2,isqrt(n)+1):
        if a[i]:a[i*i::i]=bytes((n-i*i)//i+1)
    return [p for p in range(2,n+1) if a[p]]
Q=2**14
M=2*Q**2
X=M**7
D=21
B=8
d,e=5,7
H=X**2
P=primes(Q)
theta=prod(p for p in P if p*p<=M//20 and p>7)
assert theta>(4*M*M*H)**8
# For D+1 <= r < M/10, (M/(4r))^r increases until r=M/(4 exp(1)).
# Use M/(3r) instead so the entire range lies below the turning point.
assert M**(D+1)>H*(3*(D+1))**(D+1)
assert D<min(d,e)*(B+1)
assert X==2**203
print('X=2^203, parameter limit',M,'degree at most',D,'SC4 prime product bits',theta.bit_length())
# Scaling by D! clears denominators. The l1 norm of the numerator of
# binom(x,j) before dividing by j! is at most j!.
bound=factorial(D)*H*2**(D+1)
pr=[p for p in P if p>=Q//2 and gcd(d*e,p-1)==1]
assert min(pr)>D+1
losses=[]
for a,b in ((d,e),(e,d)):
 for i in range(D+1):
    if i%a==0:continue
    lost={p for p in pr if any((b*i-a*j)%(p-1)==0 for j in range(D+1))}
    for k in range(-2,3):
        hits={p%a for p in lost if any(b*i-a*j==k*(p-1) for j in range(D+1))}
        assert len(hits)<=1
    losses.append(len(lost))
    assert prod(p for p in pr if p not in lost)>bound
assert prod(pr)>2*bound
# Probe x may lose primes dividing x, with product at most X.
assert prod(pr)>X*(factorial(D)*H+bound*X**B)
assert (X//8)**3>2**8*H
print('comparison primes',len(pr),'maximum losses',max(losses),'product bits',prod(pr).bit_length())
# Small collision control with actual frequency wraps.
for a,b in [(5,7),(7,5)]:
    counts=[]
    for i in range(1,45):
        if i%a==0:continue
        classes={}
        for p in primes(311):
            if p<79 or gcd(p-1,a*b)!=1:continue
            for j in range(45):
                k,r=divmod(b*i-a*j,p-1)
                if not r:
                    assert k and k%a
                    assert classes.setdefault(k,p%a)==p%a
                    counts.append(p)
    assert counts
    print('wrapped matches',a,b,len(counts))
# At least one of two candidate lifts has exact valuation two.
n=0
for p in primes(79):
 if p<=7:continue
 for a in [d,e]:
    for x in range(1,p):
        y=x**a
        assert ((x+p*p)**a-y)%p**2==0
        assert ((x+p*p)**a-y)%p**3
        n+=1
print('exact order lift controls',n)
# Both sharp witnesses and adjacent slope lower bounds, including parity.
for X0 in range(12,81):
    m=X0//2
    v=[comb(i,2)-m*i for i in range(X0+1)]
    assert max(v)-min(v)==m*(m+1)//2
    assert max(abs(b-a) for a,b in zip(v,v[1:]))==m
    for k in range(1,X0+1):
        for p in primes(k):
            if k%(p*p)==0:assert all((v[i+k]-v[i])%p==0 for i in range(X0+1-k))
    for a in range(1,6):
        for b in range(-5*X0,1):
            assert max(abs(b),abs(b+a*(X0-1)))>=m
            w=[a*comb(i,2)+b*i for i in [0,m,X0]]
            assert max(w)-min(w)>=m*(m+1)//2
print('sharp witnesses and quadratic lower controls',69)
