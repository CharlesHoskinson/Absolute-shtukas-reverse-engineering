from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'031'))
import curve as E
from sympy import primerange,sqrt_mod
def primes(bound=100000):
 for p in primerange(97,bound):
    if p%8!=1:continue
    r=96*pow(215,-1,p)%p if p!=215 else 0
    if pow(r,(p-1)//4,p)!=1 or pow(1-r,(p-1)//4,p)!=1:continue
    s=int(sqrt_mod(1-r,p))
    if pow(1+s,(p-1)//2,p)!=1:continue
    yield p
def start(p):
 return E.base(p,*[int(sqrt_mod(j,p)) for j in (-1,1290,25585)])
def obs(P,Q):
 A,B=E.mul(4,P),E.mul(4,Q)
 a,b,c,d=E.f(A),E.f(A,1),E.f(B),E.f(B,1)
 z=E.pair(A,B,8);i=z*z;t=z+1/z
 return i,a*a,d*d,t,a,b,c,d
def scalar(x):return int(x.to_list()[0])
def info(P,Q,p):
 i,r,s,t,a,b,c,d=obs(P,Q)
 g0=E.frob(P,Q)
 # A 32-level entry carry changes each divided logarithm by two.
 U,V=E.half(P),E.half(Q)
 def residual(W,a,b):
    Y=tuple(x**p for x in W)
    R=E.add(Y,E.add(E.mul((-a)%64,U),E.mul((-b)%64,V)))
    return [None,E.mul(32,U),E.mul(32,V),E.mul(32,E.add(U,V))].index(R)
 j=residual(U,g0[0],g0[2]);l=residual(V,g0[1],g0[3])
 g=tuple(v+32*w for v,w in zip(g0,(j%2,l%2,j//2,l//2)))
 assert (g[0]*g[3]-g[1]*g[2]-p)%64==0
 assert tuple(x%8 for x in g)==(1,0,0,1)
 Z=E.pair(P,Q,32)
 wl=Z**28*(a+b+i)/(t*E.f(E.add(P,P)))
 wm=E.f(E.add(Q,Q),1)*t/(c+d+1)
 assert wl**2==1/a and wm**2==d
 k=[2*E.log(i,t**((p-1)//4),4),*[E.log(Z,x**((p-1)//4),32) for x in (wl,wm)],*[E.log(i,E.F(x)**((p-1)//4),4) for x in (3,5,7)]]
 assert all(x**p==x for x in (i,r,s,t,a,b,c,d))
 return g,k,tuple(map(scalar,(i,r,s,t,a,b,c,d)))
if __name__=='__main__':
 for p in list(primes())[:3]:
    P,Q=start(p)
    print(p,info(P,Q,p))
    i,r,s,t,a,b,c,d=obs(P,Q)
    print('sign',scalar(b*t*c/(i*(1+s-r))))
    for h in [(31,0,0,1),(1,2,0,1),(5,0,0,1),(1,0,4,1),(1,0,0,5),(1,0,2,1)]:
        j,u,v,w,e,f,g,l=obs(*E.change(P,Q,h))
        def sign(x):return '+' if x==1 else '-' if x==-1 else str(scalar(x))
        print(h,[sign(x) for x in [j/i,u/r,v/s,w/t,e/(a if u==r else i*a),f/(b if u==r else i*s/b),g/(c if v==s else r/c),l/(d if v==s else i*d)]])
