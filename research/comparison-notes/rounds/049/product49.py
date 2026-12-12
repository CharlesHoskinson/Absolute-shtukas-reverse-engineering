from factors import *
from functools import lru_cache
E=b.E
def sign(g):return 1 if h.det(g,4)==1 else -1
def product(p,coeff,qs,X,twist=0):
 P,Q=b.start(p)
 A,B=E.half(P),E.half(Q)
 z=E.pair(P,Q,32)
 i,r,s,t,a,bb,c,d=b.obs(P,Q)
 wl=z**28*(a+bb+i)/(t*E.f(E.add(P,P)))
 wm=E.f(E.add(Q,Q),1)*t/(c+d+1)
 rad=[t.sqrt().sqrt(),wl.sqrt().sqrt(),wm.sqrt().sqrt(),*[E.F(n).sqrt().sqrt() for n in [3,5,7]]]
 rad=[v*i**((j+1)*twist) if j else v*i**twist for j,v in enumerate(rad)]
 def ev(x,g):
    y=b.obs(*E.change(P,Q,h.red(g)))
    return E.F(b.mod(x,list(map(b.scalar,y)),p))
 @lru_cache(None)
 def frame(g,k):
    U,V=E.change(A,B,h.red(g,64))
    m=b.roots(U,V)
    t0,l,u,j,y,w=[v*z**(int(n)*e%32) for v,n,e in zip(rad,k,[4,1,1,8,8,8])]
    W=[x**2 for x in m]+[t0,l/m[2],u/m[1],j,y,w]
    for n,(v,q) in enumerate(zip(W,qs)):assert v**4==ev(q,g),(p,g,k,n)
    return W
 def factor(prefix,key):
    g,k=prefix
    V=ev(coeff[names[key]],g)
    for x,n in zip(frame(g,tuple(k)),powers(gens[key])):
        V*=x**(n%4) if n>=0 else 1/x
    return V
 prefix=h.one,h.np.zeros(6,dtype=int)
 v=E.F(1);counts={key:0 for key in gens}
 for j,key in enumerate(word):
    inv=key.islower();key=key.upper()
    u=gens[key];e=sign(u[0])
    nxt=h.prod(prefix,h.invx(u) if inv else u)
    x=factor(nxt if inv else prefix,key)
    if inv:x=x**(-e) if e==-1 else 1/x
    v=x*(v if e==1 else 1/v)
    counts={a:e*n for a,n in counts.items()}
    counts[key]+=sign(prefix[0])*(-1 if inv else 1)
    prefix=nxt
    g=prefix[0]
    val=ev(X,h.one)
    assert v**4==ev(X,g)/(val if sign(g)==1 else 1/val),(j,key)
    if j==5:
        assert g==h.gamma[0] and all(prefix[1]==h.gamma[1])
        gamma=E.log(i,v,4)
 assert h.red(g,8)==h.one and all(n%4==0 for a,n in counts.items() if a.isalpha())
 return gamma,E.log(i,v,4),[counts[str(j)] for j in range(6)]
if __name__=='__main__':
 coeff=readf();q=b.marked();X=b.alpha()
 out=[]
 for p in list(b.primes())[:5]:
    for j in range(2):
        y=product(p,coeff,q,X,j)
        print(p,j,y,flush=True)
        out.append(str(y))
 assert len(set(out))==1 and y==(1,3,[1,-1,1,1,1,-1])
