"""Exact tame inertia-square rows, with the Round 30 coordinate conventions."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'030'))
from rank import A as basis
from math import lcm
from defect import ell,vee,bit,sym,local_data,mul,inv,det,np,Id,PLACES,eps
from artin import Tame
sq=(-1,1290,25585)

def prod(a,b):
    out=[0]*8
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            t=x*y
            for m,d in enumerate(sq):
                if (i&j)>>m&1:t*=d
            out[i^j]+=t
    return out

def norm(a,flips):
    for flag in flips:
        a=prod(a,[(-x if (i&flag).bit_count()%2 else x) for i,x in enumerate(a)])
    return a

def root(a,p,m,res):
    x=res%p
    assert (x*x-a)%p==0 and x
    n=p
    while n<m:
        n=min(n*n,m)
        x=(x-(x*x-a)*pow(2*x,-1,n))%n
    assert (x*x-a)%m==0
    return x

def vp(x,p):
    assert x
    j=0
    while x%p==0:x//=p;j+=1
    return j

def order(a,p):
    den=lcm(*(x.denominator for x in a))
    a=[int(x*den) for x in a]
    flags={3:[1,2],7:[1,4],5:[6]}[p]
    n=norm(a,flags)
    prec=64
    while True:
        mod=p**prec
        if p==3:vals={0:1,4:root(sq[2],p,mod,215)}
        elif p==7:vals={0:1,2:root(sq[1],p,mod,-215*pow(4,-1,p))}
        else:
            i=root(-1,p,mod,-2)
            q=root(119*pow(96,-1,mod),p,mod,i)
            vals={0:1,1:i,6:5160*q,7:5160*q*i}
        assert all(j in vals or not x for j,x in enumerate(n))
        w=sum(n[j]*x for j,x in vals.items())%mod
        if w:break
        prec*=2
    f=1 if p==5 else 2
    assert vp(w,p)%f==0
    return vp(w,p)//f-2*vp(den,p)

def tame_J(p):
    # Leading coefficients in F_(p^2) and exponents in eighths of the half-nome.
    tm=Tame(p)
    one=tm.one
    omega=tm.pow(tm.H,tm.N//8)
    i=tm.pow(omega,2 if p==7 else -2)
    root2=tm.add(omega,tm.pow(omega,-1))
    neg=lambda x:tm.mul((-1,0),x)
    div=lambda x,y:tm.mul(x,tm.pow(y,-1))
    if p==5:assert i==(3,0)
    # leading terms of (a,c,d) with the same signed Tate normalization
    data={3:((2,tm.mul((-2,0),tm.pow(omega,2))),(0,root2),(0,one)),
          7:((0,i),(0,one),(2,(2,0))),
          5:((-2,div(i,(2,0))),(-2,div(omega,(2,0))),(-2,div(omega,(2,0))))}
    (av,a),(cv,c),(dv,d)=data[p]
    uv=av-cv;su=div(a,c)
    tv=dv-cv;st2=div(d,c)
    st=tm.mul(root2,st2)
    assert uv in (0,2) and tv in (0,2) and cv in (-2,0)
    alpha=div(tm.add(tm.add(one,tm.mul(i,tm.mul(su,su)) if not uv else (0,0)),
                     st if not tv else (0,0)),tm.add(one,i))
    beta=tm.add(one,div(one,c) if not cv else (0,0))
    assert alpha!=(0,0) and beta!=(0,0)
    def sign(x,y):
        assert x==y or x==neg(y)
        return int(x!=y)
    first=sign(alpha,su) if tv else 0
    second=sign(beta,st2) if cv else 0
    q=next(j for j in range(4) if tm.pow(i,j)==tm.pow(omega,-cv))
    return first,(tv//2)*(uv//2),second,q//2

def evaluate(p):
    B=PLACES[p][1]
    g=mul(mul(inv(B,128),(1,2,0,1),128),B,128)
    if g[3]%4==3:g=tuple(-x%128 for x in g)
    assert det(g,32)==1
    k=(local_data(p)[2][1]*np.array([1,-1,1,1,1,1])*(1 if p==7 else -1))%32
    g2=mul(g,g,128)
    assert tuple(x%4 for x in g2)==Id
    w=ell(g,k)
    v=vee(g2,(2*k)%32)
    err=bit(w+sym(g,128)@w-v)
    # (first j, shuffle, second j, quartic carry) on I^2
    terms=tame_J(p)
    print("J terms",terms)
    J=sum(terms)%2
    vals=[order(a,p) for a in basis]
    mask=sum((x%2)<<j for j,x in enumerate(vals))
    print('p',p,'g',g,'k',k.tolist(),'square',g2)
    print('valuations',vals)
    print('p',p,'row',hex(mask),'ell-square minus v',err,'J',J,'rhs',err^J)
    return mask,err^J

if __name__=='__main__':
    rows=[evaluate(p) for p in (3,7,5)]
    piv={}
    def add(x):
        while x:
            i=x.bit_length()-1
            if i not in piv:piv[i]=x;return
            x^=piv[i]
    for line in (Path(__file__).resolve().parents[1]/'030/invariants.txt').read_text().splitlines():
        if 'difference' in line:add(int(line.split()[-1],16))
    assert len(piv)==14
    for x,y in rows:add(x)
    print('combined rank',len(piv))
    assert len(piv)==17
