from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'031'))
from root import *
masks=[1,4,8,240,4096,(1<<8)+(1<<9)+(1<<13),16384]
first=2**5+2**6+2**11
def norm(x,n):
 for j in range(n,0,-1):
    v,w=split(x.x,j)
    x=K(v)**2-K(rad[j-1])*K(w)**2
 return x.x
def outside(y):
 for p in (2,3,5,7,17,43,89):
    while y%p==0:y//=p
 return abs(y)
def support(m):
 x=delta(i,R,S,m)
 q=norm(x,3)
 v=outside(q.p);f=[]
 from sympy import primerange
 for p in primerange(11,100000):
    if v%p:continue
    e=0
    while v%p==0:v//=p;e+=1
    f.append((p,e))
 assert v==1
 for p,e in f:valuations(x,p,e)
 print(hex(m),'outside primes',len(f),'total norm valuation',sum(e for p,e in f))
 assert outside(q.q)==1
 for j,row in enumerate(A):
    if m>>j&1:assert all(outside(t.denominator)==1 for t in row)
def valuations(x,p,e):
 from sympy import sqrt_mod
 from itertools import product
 modulus=p**(e+1)
 n=next(k for k in range(2,p) if pow(k,(p-1)//2,p)==p-1)
 def root(d):
    u=int(pow(d,(p-1)//2,p)!=1)
    m=d*pow(n,-u,modulus)%modulus
    r=int(sqrt_mod(m,p))
    for _ in range((e+1).bit_length()):r=(r-(r*r-m)*pow(2*r,-1,modulus))%modulus
    assert r*r%modulus==m
    return (0,r) if u else (r,0)
 def ev(w,roots):
    if not level(w):return int(w.p)*pow(int(w.q),-1,modulus)%modulus,0
    a,b,j=w;u,v=ev(a,roots);c,d=ev(b,roots);h,k=roots[j-1]
    return (u+c*h+n*d*k)%modulus,(v+c*k+d*h)%modulus
 roots=list(map(root,(-1,1290,25585)))
 total=0
 for signs in product([1,-1],repeat=3):
    a,b=ev(x.x,[(k*u,k*v) for k,(u,v) in zip(signs,roots)])
    assert a or b
    j=0
    while a%p==b%p==0:a//=p;b//=p;j+=1
    assert j%2==0,(p,j)
    total+=j
 assert total==e
def run():
 for m in masks+[first]:
    support(m)
    if m==first:continue
    x=delta(i,R,S,m)
    for j,k in [(-i,S),(i,-S)]:
        y=delta(j,R,k,m)
        assert (y/x).sqrt() is not None
 print('seven invariant masks verified by square roots in E8')
if __name__=='__main__':run()
