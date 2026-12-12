"""Exact residue calculations in k[V], including the full exceptional coordinate."""
from fractions import Fraction
from math import ceil

def add(a,b,t,p):
    z=a.copy()
    for k,x in b.items():
        z[k]=(z.get(k,0)+t*x)%p
        if not z[k]:del z[k]
    return z

def step(X,p,M,l,a,c,d,wrap=False):
    # matrix entry (i,j) denotes coefficient of V^i in image of V^j
    y={}
    def plus(i,j,b):y[i,j]=(y.get((i,j),0)+b)%p
    for (i,j),x in X.items():
        plus(i,j,l*(i-j)*x)
        if wrap and i==M-1:plus(0,j,-d*a*x)
        else:plus(i+1,j,-d*x)
        plus(i,(j-1)%M,c*(a if j==0 else 1)*x)
    return {k:x for k,x in y.items() if x}

def block(p,M,l,a,c,d):
    # Build chi in ascending powers of Y=V^M
    poly=[1]
    for t in range(2,p):
        out=[0]*(len(poly)+1)
        for i,z in enumerate(poly):
            u=z*pow(a-t*a,-1,p)
            out[i]=(out[i]-t*a*u)%p
            out[i+1]=(out[i+1]+u)%p
        poly=out
    target={(M*i,M-1):(-c*z)%p for i,z in enumerate(poly) if z}
    old={(0,M-1):p-c} if c==d else {}
    poly[0]-=int(c==d)
    rem=[(-c*z)%p for z in poly]
    X={}
    for i in range(len(rem)-1,0,-1):
        q=rem[i]*pow(-d,-1,p)%p
        rem[i-1]=(rem[i-1]-q*c*a)%p
        if q:X[M*(i-1),M-1]=q
    assert rem[0]==0
    for i in range(M):
        if i==M//p-1:short=X
        if i<M-1:X=step(X,p,M,l,a,c,d)
    correction=add(X,short,-l,p)
    assert add(old,step(correction,p,M,l,a,c,d),1,p)==target
    return len(correction)

def jet(p,a,j,seed):
    # D = Euler-jV, f=V^p-a. Matrix of starting section correction.
    Q={(i,k):(i*seed+k+seed)%p for i in range(p) for k in range(p)} if seed else {}
    for t in range(p):
        J=add(step(Q,p,p,1,a,j,j,True),Q,t,p)
        if t==0:J=add(J,{(0,p-1):1},-j,p)
        if t<p-1:Q={k:(-z*pow(t+1,-1,p))%p for k,z in J.items()}
    assert J=={(i,i):j for i in range(p)}

for p,M in [(5,5),(5,25),(7,7),(11,11)]:
    for l in (0,1):
        counts=[block(p,M,l,a,c,d) for a in (1,p-1) for c in range(1,p) for d in range(1,p)]
        print('p M l',p,M,l,'blocks',len(counts),'largest correction support',max(counts))
for p in (5,7,11):
    for a in range(1,p):
        for j in range(1,p):
            for seed in (0,1,3):jet(p,a,j,seed)
    print('order',p,'jets',3*(p-1)**2)
for n in (1,2):
    for ordinary in (0,1):
        def cost(v,g):
            tau=Fraction(v,5**n)+g-ordinary-2*n
            return next(h for h in range(20) if h+tau>=min(v,h))
        print('n',n,'ordinary',ordinary,'first jet',[cost(v,g) for v,g in [(1,0),(5,1),(2,0)]])
