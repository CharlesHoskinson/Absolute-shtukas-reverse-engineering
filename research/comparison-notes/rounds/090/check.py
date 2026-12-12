from math import prod,gcd
from fractions import Fraction as Q
from itertools import combinations
def fac(n):
    a={}
    p=2
    while p*p<=n:
        while n%p==0:
            a[p]=a.get(p,0)+1
            n//=p
        p=3 if p==2 else p+2
    if n>1:a[n]=1
    return a
def val(n,p):
    assert n
    r=0
    while n%p==0:n//=p;r+=1
    return r
def local(p,r):
    assert pow(4,r,p)==p-1 and all(pow(4,k,p)!=p-1 for k in range(1,r))
    assert (p-1)%(4*r)==0
    j=1
    while pow(2,p-1,p**(j+1))==1:j+=1
    return j
hits=[]
for n in range(1,33):
    u=2**n
    factors=fac(u*u+1)
    b=prod(p**(e//2) for p,e in factors.items())
    D=prod(p for p,e in factors.items() if e%2)
    assert b*b*D==u*u+1 and D%4==1 and D>=5
    assert (2*u*u+1)**2-D*(2*u*b)**2==1
    assert (2*u*u)**2-D*(2*u*b)**2==-4*u*u
    # The columns 1 and (1+sqrt D)/2 have trace Gram determinant D.
    assert 2*((1+D)//2)-1==D
    assert Q(2,4*D)<Q(1,4)
    P=1
    for p,e in factors.items():
        r=next(k for k in range(1,n+1) if pow(4,k,p)==p-1)
        j=local(p,r)
        assert n%r==0 and (n//r)%2 and e==j+val(n,p)
        P*=p**(j//2)
    assert b%P==0 and (n//(2**val(n,2)))%(b//P)==0
    if b>P:hits.append((n,b,P))
assert hits and (5,5,1) in hits
print('32 factorizations and norm identities. Exponent contributions',hits)
# Determine the order parity before counting either prime.
for p in (1093,3511):
    assert pow(2,p-1,p*p)==1
    r=next((j for j in range(1,p) if pow(4,j,p)==p-1),None)
    if r:assert local(p,r)>=2
    print('Wieferich control',p,'first contact',r)
def inverse(A):
    n=len(A)
    B=[[Q(x) for x in row]+[Q(i==j) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        j=next(j for j in range(i,n) if B[j][i])
        B[i],B[j]=B[j],B[i]
        B[i]=[x/B[i][i] for x in B[i]]
        for j in range(n):
            if i!=j:B[j]=[x-B[j][i]*y for x,y in zip(B[j],B[i])]
    return [r[n:] for r in B]
def det(A):
    if not A:return Q(1)
    return sum((-1)**j*a*det([r[:j]+r[j+1:] for r in A[1:]]) for j,a in enumerate(A[0]))
def subsets(s):
    for j in range(1,len(s)+1):yield from combinations(s,j)
from math import lcm
count=0
for nodes in [(1,2,4,7),(0,3,6,9,27),(-5,-1,1,3,11)]:
    for S in subsets(nodes):
        weights={i:i*i+2 for i in S}
        n=len(S)
        A=[[weights[x]*x**j for j in range(n)] for x in S]
        B=inverse([list(r) for r in zip(*A)])
        for J in subsets(S):
            minors=[det([[B[S.index(i)][j] for j in cols] for i in J]) for cols in combinations(range(n),len(J))]
            content=Q(gcd(*(x.numerator for x in minors)),lcm(*(x.denominator for x in minors)))
            expected=Q(1,prod(weights[x] for x in J)*prod(abs(x-y) for x,y in combinations(S,2) if x in J or y in J))
            assert content==expected
            count+=1
print(count,'projected dual minor contents in split evaluation models')
assert det([[Q(1),Q(0)],[Q(0),Q(1,3)]])!=Q(1,9)
for n in range(1,5):
    A=2**n
    Y=64*A*A
    seen=set()
    good=bad=0
    for m in range(Y+1,2*Y,2):
        if max(fac(m).values())>1:continue
        u=A*m
        D=prod(p for p,e in fac(u*u+1).items() if e%2)
        assert D not in seen and gcd(D,2*u)==1
        seen.add(D)
        if D<A*A:bad+=1
        else:good+=1
    assert bad<A*A and good>Y//16
    print('family',A,Y,good,bad)
assert 1**2+1==2 and 7**2+1==2*5**2 # same D without interval restriction
