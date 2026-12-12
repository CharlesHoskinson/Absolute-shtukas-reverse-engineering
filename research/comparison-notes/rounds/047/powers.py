from search47 import *
from flint import fq_default_ctx
from detect import rank
class VanishingColumn(Exception):pass
def sample(p):
 E.p=p;E.F=F=fq_default_ctx(p,32);E.lam=F(96)/215;E.mu=1-E.lam
 i=(-F(1)).sqrt();r=E.lam.sqrt();s=E.mu.sqrt()
 assert r**p==r
 P=r,-i*r*(r-1);Q=1+s,s*(1+s)
 assert E.pair(P,Q,4)==i
 for _ in range(4):P=E.half(P);Q=E.half(Q)
 def frob(W):return tuple(x**p for x in W)
 def sub(W,V):return E.add(W,(V[0],-V[1]))
 D,H=E.mul(32,P),E.mul(32,Q)
 def entry(W):
    a=b=0
    for j in range(6):
        t=[None,D,H,E.add(D,H)].index(E.mul(32>>j,W))
        if t&1:a+=1<<j;W=sub(W,E.mul(1<<j,P))
        if t&2:b+=1<<j;W=sub(W,E.mul(1<<j,Q))
    assert W is None
    return a,b
 u,w=entry(frob(P));v,x=entry(frob(Q));g=(u,v,w,x)
 assert (u*x-v*w-p)%64==0 and not w%4 and x%4==1
 if tuple(j%8 for j in g)==(1,0,0,1):return
 P,Q=E.add(P,P),E.add(Q,Q)
 ii,rr,ss,t,a,b,c,d=obs(P,Q)
 assert (ii,rr,ss)==(i,r,s)
 Z=E.pair(P,Q,32)
 wl=Z**28*(a+b+i)/(t*E.f(E.add(P,P)))
 wm=E.f(E.add(Q,Q),1)*t/(c+d+1)
 k=[E.log(i,t.sqrt()**(p-1),4),*[E.log(Z**2,j.sqrt()**(p-1),16) for j in (wl,wm)],*[int(pow(j,(p-1)//2,p)!=1) for j in (3,5,7)]]
 m=next(m for m in (2,4) if all(y**(p**m)==y for y in [i,r,s,t,a,b,c,d]))
 def bit(y):
    if y==0:raise VanishingColumn(p)
    assert y!=0 and y**(p**m)==y
    return int(y**((p**m-1)//2)!=1)
 h=215*r/4;l=215*s
 basis=[1,i,h,h*i,l,l*i,h*l,h*l*i]
 def col(j):return sum(F(z.numerator%p)/(z.denominator%p)*y for z,y in zip(cols[j],basis))
 def mask(*js):return sum(bit(col(j)) for j in js)%2
 X=(1+i*r/(1+s)+t*d/c)/(1+i)*(1+1/c)/c
 bits=[bit(y) for y in [t,a,b,c,d,Z**4]]+[mask(*js) for js in [(0,),(2,),(3,),(4,5,6,7),(12,),(8,9,13),(14,)]]+[bit(1+i*b),bit(F(89)),bit(20+h)]
 return (p,g,k,m,sum(x<<j for j,x in enumerate(bits)),bit(X)^mask(5,6,11))
if __name__=='__main__':
 rows=[]
 for p in primerange(101,2000):
    if pow(1290,(p-1)//2,p)!=1:continue
    try:z=sample(p)
    except VanishingColumn:continue
    if z:
        rows.append(z)
        if len(rows)>=24 and rank(r[4] for r in rows)>=9:break
 print(json.dumps(rows))
