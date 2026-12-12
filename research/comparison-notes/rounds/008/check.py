"""Exact screening on the archived high-dyadic grid. No floating arithmetic."""
from pathlib import Path
from math import gcd,isqrt
from collections import Counter,defaultdict
import csv

def d(n):
    z=1
    if n%2==0:
        assert n%16==0
        z=4 if n%32 else 8
        while n%2==0:n//=2
    p=3
    while p*p<=n:
        if n%p==0:
            z*=p
            while n%p==0:n//=p
        p+=2
    return z*n

def certificate(l,h):
    r=h-l
    a,b,c=map(d,(l,r,h))
    M=a*b*c
    u=a*c*((h//c)*pow(a,-1,b)%b)
    J=(4*u-h-l)%(4*M)
    m=min(J,4*M-J)
    K=l*l-6*l*h+h*h
    A=max(a*c,b)
    assert m and m*m not in (K,-K)
    assert (m*m-K)%(8*a*c)==0 and (m*m+K)%(2*b)==0
    assert m*m>=max(8*a*c,2*b)-abs(K)
    original=16*abs(K)<=A
    broad=4*abs(K)<=max(8*a*c,2*b)
    direct=2*abs(K)<=h*m
    assert not original or broad
    assert not broad or direct
    T=(8*h*J+3*K)%(32*h*M)
    B=min(T,32*h*M-T)
    assert not direct or B>=2*abs(K)
    return M,m,K,original,broad,direct,B

def grid():
    path=Path(__file__).resolve().parents[2]/'hodge-grid-4194304.tsv'
    groups=defaultdict(list)
    for row in list(csv.reader(path.open(),delimiter='\t'))[1:]:
        lo,hi,h,l,r,j,D=map(int,row)
        if 4*l<=h<=8*l:groups[l,h].append((lo,hi,h*j//D))
    counts=Counter()
    for (l,h),rows in groups.items():
        M,m,K,old,broad,crt,B=certificate(l,h)
        assert all(abs(4*u-h-l)>=m for lo,hi,u in rows)
        for name,test in zip(('all','AHE25','square','distance','band','double'),(True,old,broad,crt,B>abs(K),B>=2*abs(K))):
            if not test:continue
            counts[name,'triples']+=1
            counts[name,'lifts']+=len(rows)
            counts[name,'subunit triples']+=int(min(rows)[1]<10**50)
        if B>abs(K):
            assert all(lo*32*h*h>=3*(B-abs(K))*10**50 for lo,hi,u in rows)
        if crt:
            # Compare to the weaker rational constant 3 in place of pi.
            assert all(lo*8*h>=3*m*10**50 for lo,hi,u in rows)
    print(dict(counts))
    print('example',certificate(76832,448125))
    print('example with smallest archived interior size passing the distance test')
    print(min((min(rows),l,h,certificate(l,h)) for (l,h),rows in groups.items() if certificate(l,h)[-2]))

def exhaustive(X):
    count=Counter()
    for h in range(16,X+1):
        for l in range((h+7)//8,h//4+1):
            if l*(h-l)*h%16 or gcd(l,h)!=1:continue
            M,m,K,old,broad,crt,B=certificate(l,h)
            count['triples']+=1
            count['old']+=old
            count['square']+=broad
            count['distance']+=crt
            count['band']+=B>abs(K)
            count['double']+=B>=2*abs(K)
            count['absK square']+=isqrt(abs(K))**2==abs(K)
    print('all eligible in interval through',X,dict(count))
if __name__=='__main__':
    grid()
    exhaustive(4096)
