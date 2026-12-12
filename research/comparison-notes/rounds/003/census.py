"""Exact AHE14 census at J <= 5. Run from project root."""
from math import gcd
from collections import Counter
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'001'))
from residual import powers,merge

def fractions(A,D):
    # 0 < q*(Dp-Aq) < sqrt(5)*D. Reduced, p positive.
    for h in (1,2):
        q=(-h*pow(A,-1,D))%D+D
        while (h*q)**2<5*D*D:
            p=(h+A*q)//D
            if gcd(p,q)==1:yield p,q
            q+=D
    a,b=A,D
    P0,Q0,P,Q=0,1,1,0
    while b:
        t,u=divmod(a,b)
        if Q:
            for l in range(-3,4):
                if not l:ms=(1,)
                elif l==1:ms={0,1,2,3,4,t-4,t-3,t-2,t-1}
                else:
                    start=1-(l*Q0//Q)
                    ms=range(start,start+2)
                for m in ms:
                    q=m*Q+l*Q0
                    if Q<=q<t*Q+Q0:
                        p=m*P+l*P0
                        h=D*p-A*q
                        if h>0 and (q*h)**2<5*D*D and gcd(m,l)==1:yield p,q
        P0,Q0,P,Q=P,Q,t*P+P0,t*Q+Q0
        a,b=b,u

def scan(X):
    counts=Counter()
    out=[]
    for two in powers(2,X,16):
        for three in powers(3,X,3):
            for A,D in ((two,three),(three,two)):
                for c,b in fractions(A,D):
                    H=D*c;R=A*b;L=H-R
                    if H>X or L>R or gcd(b*c,6)!=1:continue
                    counts['oriented']+=1
                    k,m=0,1
                    for n,z in ((L,L),(b,H+L),(c,H)):
                        mod=n*n//gcd(n,5)
                        k,m=merge(k,m,z*pow(2,-1,mod)%mod,mod)
                    k,m=merge(k,m,H if A==two else 0,4 if two==16 else 8)
                    k,m=merge(k,m,H if A==three else 0,3)
                    for u in range(k or m,H,m):
                        N=(L*b*c)**2
                        J=N//gcd(N,3*u*u-2*(L+H)*u+L*H)
                        assert J in (1,5)
                        out.append((L,R,H,u,J))
    return counts,sorted(out)

def brute(X):
    def parts(n):
        m=n;d=1
        for p in (2,3):
            if m%p==0:
                d*=3 if p==3 else (4 if m%32 else 8)
                while m%p==0:m//=p
        z=m
        for i in range(5,m+1,2):
            if z%i==0:
                d*=i
                while z%i==0:z//=i
            if z==1:break
        return m,d
    rows=[None]+[parts(i) for i in range(1,X+1)]
    for H in range(16,X+1):
        for L in range(1,H//2+1):
            R=H-L
            if L*R*H%16 or gcd(L,R)>1:continue
            (l,a),(r,b),(h,c)=map(rows.__getitem__,(L,R,H))
            for u in range(a*c,H,a*c):
                if (H-u)%(b*c):continue
                N=(l*r*h)**2
                J=N//gcd(N,3*u*u-2*(L+H)*u+L*H)
                if J<=5:yield L,R,H,u,J

if __name__=='__main__':
    for D in range(2,55):
        for A in range(1,68):
            if gcd(A,D)>1:continue
            want={(p,q) for q in range(1,3*D) for p in range(A*q//D+1,A*q//D+4)
                  if gcd(p,q)==1 and (q*(D*p-A*q))**2<5*D*D}
            got=list(fractions(A,D))
            assert sorted(want)==sorted(got),(A,D,want,got)
    assert scan(2048)[1]==sorted(brute(2048))
    print('Direct checks agreed on fractions and lifts through 2048.',flush=True)
    for bits in map(int,sys.argv[1:]):
        print(bits,scan(1<<bits),flush=True)
