"""Entire high-dyadic simultaneous interpolation search. Exact integers only."""
from math import gcd
from collections import Counter
import sys

def nearby(a,b):
    # Enumerate all positive reduced p/q with q*abs(a*q-b*p)<b and nonzero error.
    n,d=a,b
    p0,q0,p1,q1=0,1,1,0
    first=True
    while d:
        t,r=divmod(n,d)
        if not first:
            for m in sorted({1,2,t-2,t-1}):
                if 0<m<t:
                    p,q=p0+m*p1,q0+m*q1
                    if p and 0<q*abs(a*q-b*p)<b:yield p,q
        p0,q0,p1,q1=p1,q1,t*p1+p0,t*q1+q0
        if p1 and 0<q1*abs(a*q1-b*p1)<b:yield p1,q1
        first=False
        n,d=d,r

def merge(x,m,y,n):
    assert gcd(m,n)==1
    return x+m*(((y-x)*pow(m,-1,n))%n),m*n

def interior(L,R,H,b,c,dyad):
    # unknown u; all large-prime constraints combined with exact 2,3 grid
    k,m=0,1
    for n,t in [(L,L),(b,H+L),(c,H)]:
        k,m=merge(k,m,t*pow(2,-1,n*n)%(n*n),n*n)
    k,m=merge(k,m,0 if H%2==0 else H,dyad)
    k,m=merge(k,m,0 if H%3==0 else H,3)
    start=k or m
    if start<H:
        assert (3*start**2-2*(L+H)*start+L*H)%(L*b*c)**2==0
        return (start,m,1+(H-1-start)//m)
    return None

def powers(base,X,first):
    v=first
    while v<=X:
        yield v
        v*=base

def scan(X,retain=False):
    stats=Counter(); combos=set(); solutions=[]
    for two in powers(2,X,16):
        for three in powers(3,X,3):
            stats['power_pairs']+=1
            # fixed alpha,beta with R=alpha*b, H=beta*c
            for alpha,beta in ((two,three),(three,two)):
                for c,b in nearby(alpha,beta):
                    H=beta*c;R=alpha*b;L=H-R
                    if H>X or not 0<L<=R or gcd(b*c,6)!=1:continue
                    assert gcd(L,R)==1 and gcd(L,6)==1 and L*b*c<H
                    stats['residual_oriented']+=1
                    if retain:combos.add((L,R,H))
                    if L*L>=2*H:continue
                    stats['small_L']+=1
                    ans=interior(L,R,H,b,c,4 if two==16 else 8)
                    if ans:solutions.append((L,R,H,*ans))
    return stats,combos,solutions

def test():
    for a in range(1,90):
        for b in range(2,75):
            if gcd(a,b)!=1:continue
            want={(p,q) for q in range(1,b) for p in [a*q//b,a*q//b+1] if p>0 and gcd(p,q)==1 and 0<abs(a*q-b*p)*q<b}
            got=list(nearby(a,b));assert set(got)==want and len(got)==len(want),(a,b,got,want)
    w=set()
    for h in range(3,1025):
        for l in range(1,h//2+1):
            r=h-l
            if gcd(l,r)>1 or gcd(l,6)>1 or (r*h)%48 or gcd(r,6)==1 or gcd(h,6)==1:continue
            v=r*h
            for p in (2,3):
                while v%p==0:v//=p
            if l*v<h:w.add((l,r,h))
    assert w==scan(1024,True)[1]
    print('Exact approximation and brute-force triple checks agreed.')
if __name__=='__main__':
    test()
    for bits in map(int,sys.argv[1:]):
        s,_,sols=scan(1<<bits)
        print(bits,dict(s),len(sols),sols[:3],flush=True)
