"""Independent finite replay of the tower and endpoint tests."""
from math import comb
from fractions import Fraction as Q

def rank(rows,p):
    a=[r[:] for r in rows]
    n=0
    for j in range(len(a[0])):
        i=next((i for i in range(n,len(a)) if a[i][j]%p),None)
        if i is None:
            continue
        a[n],a[i]=a[i],a[n]
        pivot=pow(a[n][j],-1,p)
        for i in range(n+1,len(a)):
            s=a[i][j]*pivot
            a[i]=[(x-s*y)%p for x,y in zip(a[i],a[n])]
        n+=1
    return n

def choose(e,i):
    return (-1)**i if e==-1 else comb(e,i)

for p in (5,7,11):
    checks=0
    for m in (1,2,3):
        N=p*m
        for q in range(p):
            cols=[[(j+q)*(i==j)+j*(i==j-1) for i in range(N)] for j in range(N)]
            tests=[[choose(q-1,j-i) if j>=i else 0 for i in range(N)] for j in range(p-1,N,p)]
            assert rank(cols,p)==N-m and rank(tests,p)==m
            for row in tests:
                for col in cols:
                    assert sum(x*y for x,y in zip(row,col))%p==0
                    checks+=1
            assert sum(x*comb(p-q,i) for i,x in enumerate(tests[0]))%p==1
    print('prime',p,'weighted matrix checks',checks)
    for n in (1,2):
        M=p**n
        for k in range(1,M+2):
            P=1
            while p*P<=k:
                P*=p
            rho=Q(P-1,P*(p-1))
            L=max(n,2*n-Q(p,M))
            j=next(i for i in range(p+1) if i==p or i>=rho+L)
            assert j==(1 if n==1 else 4)+(k>=M)
            assert (p-1+j-L>=p)==(k>=M)
    print('normal orders checked through',p*p+1)
count=0
for p in (3,5,7):
    for v in range(1,4):
        for power in (1,2):
            modulus=p**(v*power)
            for a in range(modulus):
                if p*a%modulus==0:
                    assert a*p**power%modulus==0
                    if power==2:
                        assert a%p**v==0
                count+=1
print('torsion coefficient cases',count)
