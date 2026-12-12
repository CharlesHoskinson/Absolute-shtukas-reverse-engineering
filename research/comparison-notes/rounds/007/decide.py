"""Certified comparison to unit size on rational AHE14 inputs, including endpoints."""
from math import isqrt
from pathlib import Path
import csv

def up(n,d):
    return -(-n//d)

def enclose(l,h,bits):
    # Enclose 1-E/K by the classical AGM gap sum with dyadic outward rounding.
    S=1<<bits
    a=A=S
    b=isqrt((h-l)*S*S//h)
    B=b+1
    lo=S*l//(2*h)
    hi=up(S*l,2*h)
    steps=bits//4
    for i in range(steps):
        lo+=(max(0,a-B)**2<<i)//(4*S)
        hi+=up((A-b)**2<<i,4*S)
        a,A,b,B=(a+b)//2,up(A+B,2),isqrt(a*b),isqrt(A*B)+1
    return lo,hi+up((A-b)**2<<steps,2*S),S

def compare(l,h,j,D):
    """Return sign(size-1), bits used. Requires 0<l<h and D>0."""
    if not 0<l<h or D<=0:raise ValueError('invalid Legendre or grid denominator')
    if j<=0 or j>=D:return 1,0
    if h*j==l*D:return -1,0
    if h*j>l*D:l,j=h-l,D-j
    bits=16
    while True:
        lo,hi,S=enclose(l,h,bits)
        if hi*D<j*S:return -1,bits
        if lo*D>j*S:return 1,bits
        bits*=2

def count_below(l,h,D,start,stride):
    """Count all subunit lifts in the infinite progression j=start mod stride."""
    if D<1 or stride<1 or not 0<l<h:raise ValueError('invalid data')
    bits=16
    while True:
        left,L,S=enclose(l,h,bits)
        right,R,_=enclose(h-l,h,bits)
        # strict lower threshold and reflected upper threshold
        def floor_at(v,r):return (D*v-r*S)//(stride*S)
        a,b=floor_at(left,start),floor_at(L,start)
        c,d=floor_at(right,D-start),floor_at(R,D-start)
        if a==b and c==d:return max(0,-c-a-1),bits
        bits*=2

if __name__=='__main__':
    from collections import Counter
    root=Path(__file__).resolve().parents[2]
    runs=Counter();cases={}
    for row in csv.reader(open(root/'hodge-grid-4194304.tsv'),delimiter='\t'):
        if row[0].startswith('lo'):continue
        lo,hi,H,L,R,j,D=map(int,row)
        sign,b=compare(L,H,j,D)
        assert hi<10**50 if sign<0 else lo>10**50
        runs[sign,b]+=1
        cases.setdefault((L,H,D),[]).append((j,sign))
    def reduced(n):
        v=1
        while n%2==0:v*=2;n//=2
        prod=1 if v==1 else 4 if v==16 else 8
        p=3
        while p*p<=n:
            if n%p==0:
                prod*=p
                while n%p==0:n//=p
            p+=2
        return prod*n
    counts=Counter()
    for (l,h,D),rows in cases.items():
        u,v=reduced(l),reduced(h-l)
        start=u*((D*pow(u,-1,v))%v)
        n,b=count_below(l,h,D,start,u*v)
        assert n==sum(s<0 for j,s in rows)
        counts[b]+=1
    print(sum(runs.values()),'individual checks',dict(sorted(runs.items())))
    print(len(cases),'progression counts',dict(sorted(counts.items())))
    # Deliberately straddle a boundary at 100 binary places.
    lo,hi,S=enclose(1,3,256)
    j=lo>>156
    assert (hi>>156)==j
    pair=[compare(1,3,k,1<<100) for k in [j,j+1]]
    assert [s for s,b in pair]==[1,-1]
    print('100-bit boundary pair',pair)
