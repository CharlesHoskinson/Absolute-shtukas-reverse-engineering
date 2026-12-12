"""Small lattice checks, plus actual arithmetic inputs for the sieve."""
from math import gcd, comb, prod, isqrt
from itertools import product, combinations

def val(x,p):
    if not x: return 1000
    a=0
    while x%p==0:
        a+=1
        x//=p
    return a

def index(cols,p):
    return min(val(a*d-b*c,p) for (a,b),(c,d) in combinations(cols,2))

def verify():
    count=0
    possible=set()
    for p in [2,3,5]:
        for s,j,c in product(range(5),range(1,6),range(2*p*p+1)):
            v=min(s,val(c,p))
            if j<=v:continue
            H,Z=(p**s,0),(c,p**j)
            L=s+j-v
            assert index([H,Z],p)==s+j
            # clear only unit denominators in primitive direction
            if v<s:
                r,t=c//(p**v),-p**(s-v)
            else:
                r,t=-c//(p**s),1
            assert min(val(r,p),val(t,p))==0
            assert r*H[0]+t*Z[0]==0 and val(t*Z[1],p)==L
            for x,y in product([0,1,p,p*p],[0,1,p,p*p,p**3,p**4]):
                cols=[H,Z,(x,y)]
                I=index(cols,p)
                a=I-index(cols+[(1,0)],p)
                b=I-index(cols+[(0,1)],p)
                m=index(cols+[(1,0)],p)-index(cols+[(1,0),(0,1)],p)
                assert m==min(j,val(y,p))
                assert max(0,b-a)<=m<=min(j,b) and b<=L
                if m<j-v:assert a<=v and b<=m+v
                if v==0:assert a==max(0,b-j)
                if v==0:
                    assert m==min(j,b)
                if j==1:possible.add((s,b,m))
                count+=1
    print('lattices',count,'j=1 distinct triples',len(possible))
    for s in range(5):
        assert all((s,b,min(1,b)) in possible for b in range(s+2))
verify()

def primes(R):
    P=[]
    for n in range(2,R+1):
        if all(n%p for p in P if p*p<=n):P.append(n)
    return P

for t in range(8,81,6):
    D=t*t
    e=t**3
    R=1<<((e//16).bit_length()-1)
    P=primes(R)
    M=18*prod(P[2:])
    X=1<<e
    assert M<=18*2**(2*R)
    assert R**len(P)>=comb(R,R//2)
    assert X>18*M*(1+2*isqrt(X))
    assert D%2==0 and D%3!=0
    print('t, R, forced odd primes, modulus bits',t,R,len(P)-1,M.bit_length())
# A small squarefree pair checked by trial division. Uses a smaller
# interval scale for the progression demonstration only.
D=64
R=16
M=18*prod(primes(R)[2:])
n=next(i for i in range(1,M,2) if i%9==4 and (i-1)%(M//18)==0)
for i in range(1,100):
    a=n+M*i
    if all(a%(p*p) not in (0,2) for p in primes(isqrt(a))):
        B=a**D-(a-2)**D
        assert val(B,3)==1 and all(B%p==0 for p in primes(R)[1:])
        print('small progression example n, n-2, depth at 3',a,a-2,val(B,3))
        break
else: raise AssertionError
