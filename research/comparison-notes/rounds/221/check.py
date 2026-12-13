"""Reuse the certified Pell minima, then vary j to test the local formulas."""
from pathlib import Path
from math import gcd,lcm,prod
from runpy import run_path
old=run_path(str(Path(__file__).resolve().parents[1]/'214'/'check.py'))

def val(n,p):
    assert n
    a=0
    while n%p==0:
        a+=1
        n//=p
    return a

def order(p,n):
    a,b=1,0
    for d in range(1,2*n+1):
        a,b=(17*a+24*b)%p,(12*a+17*b)%p
        if (a,b)==(1,0):
            return d
    raise AssertionError(p)

for n,j0 in ((210,29881),(420,59802)):
    x,y=1,0
    for _ in range(n):
        x,y=3*x+4*y,2*x+3*y
    ps=set(old['fx'])|set(old['fy'])
    if n==420:ps.update(old['px'])
    P=prod(ps)
    H=x*x
    Z=x*y//P
    assert Z>=403*n and lcm(Z,2*n)<=210*Z
    control=None
    for j in range(j0-350,j0+6):
        u=H-4*P*j
        if not 1<u<H: continue
        U,V=Z*x-4*j*y,Z*y-2*j*x
        assert Z*u==x*U and Z*(u-1)==2*y*V
        E=lcm(u,u-1,H-u)
        if j==j0:
            print('n, Z, j, full excess:',n,Z,j,gcd(E,P**E.bit_length())//P)
        for p in ps:
            if p<5: continue
            w=val(E,p)
            assert w==1+max(val(j,p),val(U if x%p==0 else V,p))
            assert (w>1)==(j%p==0)
            if w==1:continue
            d=order(p,n)
            s=1 if p%8 in (1,7) else -1
            assert (2*n)%d==(p-s)%d==0
            g=gcd(d,Z)
            k=Z*Z-8*(j-s*(j//p))**2
            assert k and k%(g*g)==0 and (2*n//gcd(2*n,Z))%(d//g)==0
            e=val(H*(H-1),p)
            if w>e and control is None:
                control=(n,j,p,d,e,w)
    assert control and control[1]!=j0
    print('Nearby lift n,j,p,d,gap depth,lcm depth:',control)
