from math import isqrt
from itertools import permutations
from fractions import Fraction as Q

def prime(p):
    return p>1 and all(p%i for i in range(2,isqrt(p)+1))
def trim(f,l):
    f=[a%l for a in f]
    while f and f[-1]==0:f.pop()
    return f
def rem(f,g,l):
    f=f[:]
    while len(f)>=len(g):
        c=f[-1]*pow(g[-1],-1,l)%l
        for i,x in enumerate(reversed(g)):f[-i-1]=(f[-i-1]-c*x)%l
        while f and not f[-1]:f.pop()
    return f
def common(f,g,l):
    while g:f,g=g,rem(f,g,l)
    return f
def cheb(n):
    a,b=[0]*(n+1),[1]+[0]*n
    for _ in range(n):
        a,b=b,[-a[0]]+[x-y for x,y in zip(b,a[1:])]
    return [2*x-y for x,y in zip(b,[0]+a)],a
def derivative(f):
    return [i*x for i,x in enumerate(f) if i]
def table(n):
    q=10*n+12
    out=[]
    for x in range(5):
        u,v,d,e=2,x,0,1
        for _ in range(1,n):u,v,d,e=v,(x*v-u)%5,e,(v+x*e-d)%5
        out.append(((q*(u+v)-1)%5,q*(d+e)%5))
    return out
for i in range(1,121):assert table(i)==table(i+120)
assert table(7)==[(0,1),(0,4),(2,0),(4,1),(1,4)]
assert table(11)!=table(7)
ns=[p for p in range(7,2000,120) if prime(p)]
for p in ns:
    q=10*p+12
    assert q%4==2 and q*4>2*p-1 and table(p)==table(7)
    # Laurent substitution check in the first two degrees
    if p<350:
        c,_=cheb(p)
        d,_=cheb(p-1)
        f=[q*(x+y) for x,y in zip(c,d+[0])]
        f[0]-=1
        assert f[0]%2 and f[-1]%4==2 and all(x%2==0 for x in f[1:])
        z=[0]*(2*p+1)
        from math import comb
        for i,t in enumerate(f):
            for j in range(i+1):z[p+i-2*j]+=t*comb(i,j)
        assert [(i,t) for i,t in enumerate(z) if t]==[(0,q),(1,q),(p,-1),(2*p-1,q),(2*p,q)]
print('CM sample primes',ns,'period 120, derivative table, Eisenstein and Laurent checks')
count=0
for p in [n for n in range(5,90) if prime(n)]+[347]:
    c,s=cheb(p)
    f=[x-3*y for x,y in zip(c,s)]
    d=derivative(f)
    for i in range(p+2):
        def at(a,j):return a[j] if 0<=j<len(a) else 0
        assert 4*at(d,i)-at(d,i-2)==p*(13*at(s,i)-at(s,i-2))-3*at(s,i-1)+3*p*at(f,i)
    for l in set([2,3,5,7,11,13,17,19,p]):
        # Successive gcd with Hasse derivatives through order three
        from math import comb
        g=trim(f,l)
        for j in range(1,4):
            g=common(g,trim([comb(i,j)*f[i] for i in range(j,len(f))],l),l)
        assert len(g)==1
        count+=1
print('Old family derivative identities and multiplicity checks',count)
assert all(x%2==0 for x in derivative([1,0,0,0,1]))
for b in range(1,14):
    vals=sorted({Q(i,j) for j in range(1,3*b+1) for i in range(j+1)})
    assert min(y-x for x,y in zip(vals,vals[1:]))>=Q(1,9*b*b)
for n in range(2,7):
    # Cyclic simultaneous shifts of a zero-sum pattern. All averaged deficits coincide.
    for a in permutations(range(n)):
        t=[[max(a)-a[(i+h)%n] for i in range(n)] for h in range(n)]
        assert len(set(map(sum,zip(*t))))==1
        assert max(map(max,t))<=n*Q(sum(map(sum,t)),n*n)
assert max([0,0,1])>Q(1,3)
print('13 denominator grids and cyclic orbit checks through size six')
