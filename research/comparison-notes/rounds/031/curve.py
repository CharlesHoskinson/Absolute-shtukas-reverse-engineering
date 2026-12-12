from flint import fq_default_ctx
from functools import lru_cache
@lru_cache(None)
def field(p):
    return fq_default_ctx(p,8)
def init(q):
    global F,p,lam,mu
    p=q;F=field(p);lam=F(96)/215;mu=1-lam
def add(P,Q):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and y==-v:return None
    t=(3*x*x-2*(1+lam)*x+lam)/(2*y) if x==u else (v-y)/(u-x)
    z=t*t+1+lam-x-u;return z,t*(x-z)-y
def mul(n,P):
    Q=None
    while n:
        if n&1:Q=add(Q,P)
        n//=2;P=add(P,P)
    return Q
def half(P):
    x,y=P;a,b,c=[(x-e).sqrt() for e in (0,1,lam)]
    if a*b*c!=-y:a=-a
    s=a*b+a*c+b*c
    Q=x+s,-y-(a+b+c)*s
    assert add(Q,Q)==P
    return Q
def f(P,e=0):
    x,y=P
    return (3*x*x-2*(1+lam)*x+lam)/(2*y)-y/(x-e)
def miller(P,Q,n):
    u,v=Q;out=F(1)
    while n>1:
        x,y=P;out=out**2;n//=2
        if y==0:
            assert n==1
            return out*(u-x)
        m=(3*x*x-2*(1+lam)*x+lam)/(2*y)
        P=add(P,P)
        out*=((v-y)-m*(u-x))/(u-P[0])
    assert False
def pair(P,Q,n):return miller(P,Q,n)/miller(Q,P,n)
def orient():
    init(2857)
    A=F(231),F(2726);B=F(262),F(2508)
    i=F(896);z=F(1133)
    r,y=add(A,A);s,w=add(B,B);s-=1
    print('signs',y/(i*r*(r-1)),w/(s*(1+s)), 'pair exponent',next(n for n in range(8) if z**n==pair(A,B,8)))
    print('eps',f(A,lam)/(i*f(A)*f(A,1)),f(B,lam)/(f(B)*f(B,1)))
if __name__=='__main__':orient()
def base(q,i,r,s):
    init(q);i=F(i);r=F(4*r)/215;s=F(s)/215
    assert i*i==-F(1) and r*r==lam and s*s==mu
    A=r,-i*r*(r-1);B=1+s,s*(1+s)
    assert pair(A,B,4)==i
    return half(half(half(A))),half(half(half(B)))
def change(P,Q,g):
    a,b,c,d=g
    return add(mul(a,P),mul(c,Q)),add(mul(b,P),mul(d,Q))
def log(z,x,n):
    return next(i for i in range(n) if z**i==x)
def frob(P,Q):
    z=pair(P,Q,32)
    assert z**16==-F(1)
    T,U=[tuple(x**p for x in pt) for pt in (P,Q)]
    # Recover coordinates one binary digit at a time.
    D,E=mul(16,P),mul(16,Q)
    def coords(W):
        a=b=0
        for j in range(5):
            h=mul(16>>j,W)
            t=[None,D,E,add(D,E)].index(h)
            if t&1:a+=1<<j;W=add(W,mul(32-(1<<j),P))
            if t&2:b+=1<<j;W=add(W,mul(32-(1<<j),Q))
        assert W is None
        return a,b
    a,c=coords(T);b,d=coords(U)
    assert (a*d-b*c-p)%32==0 and a%4==d%4==1 and b%4==c%4==0
    return (a,b,c,d)
def normbit(alpha,broot,croot):
    if croot**p==croot:
        sign=alpha**((p-1)//2)
    else:
        assert croot**p==-croot
        sign=alpha**((p+1)//2)/broot
    assert sign**2==1
    return int(sign!=1)
def observe(P,Q):
    A,B=mul(4,P),mul(4,Q)
    a,b,c,d=f(A),f(A,1),f(B),f(B,1)
    r=a*a;s=d*d
    Z=pair(P,Q,32);z=Z**4;i=z*z;two=z+1/z
    assert f(A,lam)==-i*a*b and f(B,lam)==c*d
    u=r/(1+s);t=1-u*u;e=1+u*u
    rt=two*d/c;ru=a/c;re=1/c
    assert rt**2==t and ru**2==u and re**2==e/2
    j1=normbit((1+i*u+rt)/(1+i),ru,rt)
    j2=normbit(1+re,d/c,re)
    j3=log(i,re**((p-1)//2),4)//2
    J=j1^j2^j3^(int(ru**p!=ru)&int(rt**p!=rt))
    wl=z**7*(a+b+i)/(two*f(add(P,P)))
    wm=f(add(Q,Q),1)*two/(c+d+1)
    assert wl**2==1/a and wm**2==d
    k=[log(i,two**((p-1)//2),4),log(Z**2,wl**((p-1)//2),16),log(Z**2,wm**((p-1)//2),16),int(pow(3,(p-1)//2,p)!=1),0,0]
    return (i,r,s),J,k
