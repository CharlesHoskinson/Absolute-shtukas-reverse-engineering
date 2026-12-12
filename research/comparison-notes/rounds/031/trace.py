from bridge import *
from math import lcm
from fractions import Fraction as Fr
from defect import bit,vee,ell,mul,det,sym,np
from local import Tame,coords,powpair
def lead(t,x,prec):
    p=t.p;m=p**prec
    def lift(n,d,b):
        assert (b*b*d-n)%p==0
        q=p
        while q<m:
            q*=q;b=(b-(b*b*d-n)*pow(2*b*d,-1,q))%q
        return b%m
    def coeff(w,n):
        if not n:return [w]
        a,b=split(w,n)
        return coeff(a,n-1)+coeff(b,n-1)
    assert level(x.x)<=3
    vv=coeff(x.x,3);den=lcm(*(int(z.q) for z in vv))
    z=[int(u*den) for u in vv]
    def order(a):
        if a%m==0:return prec
        e=0
        while a%p==0:e+=1;a//=p
        return e
    if p==7:
        R0=lift(1290,1,-215*pow(4,-1,p))
        # R rational and S ramified.
        v=[z[j]+R0*z[j+2] for j in (0,1,4,5)]
        leading=860
    else:
        # S/R=i*B with B congruent to 4.
        B=lift(-595,30,4)
        v=[z[0]-1290*B*z[7],z[1]+1290*B*z[6],z[2]-B*z[5],z[3]+B*z[4]]
        leading=-96
    e=min(2*order(u)+j//2 for j,u in enumerate(v))
    assert e<2*prec
    w=e%2;h=e//2
    aa,bb=[u//p**h%p for u in v[2*w:2*w+2]]
    im=t.pow(t.H,t.it*(1 if p==7 else -1))
    cf=t.add((aa,0),t.mul((bb,0),im))
    value=t.unit(t.logs[cf])
    if w:value=t.prod(value,(Fr(1,2),Fr(0)));value=t.prod(value,t.mono(leading))
    return t.quot(t.prod(value,t.powm(t.mono(p),h)),t.mono(den))
def local(p,D,Z,flip=0):
    t=Tame(p);m=t.mono;div=t.quot;power=t.powm;act=t.act
    def prod(*xs):
        y=t.unit(0)
        for x in xs:y=t.prod(y,x)
        return y
    def tau(n,k=1):return Fr(k,n),Fr(0)
    def omega(n):return t.rootunity(Fr(1,n))
    def out(x):return str(x[0])+':'+str(x[1]%t.N)
    def exact(w):
        z=lead(t,w,256)
        assert t.eq(z,lead(t,w,512))
        return z
    D0=exact(D);Z0=exact(Z)
    ori=1 if p==7 else 31
    zg,ig,lg,_=t.orientation(ori)
    im=t.unit(ig);two=t.unit(lg)
    if p==7:
        aa=im;cc=m(1);dd=prod(m(2),tau(4))
        sqplus=div(prod(m(4),tau(2)),two)
        y=t.neg(dd)
        bp=m(1);ap=prod(m(2),tau(8))
        qp=prod(m(2),two,tau(8))
        f32=prod(m(2),tau(16))
        u0=prod(t.neg(im),m(2))
        n0=div(prod(im,dd),m(2))
        alt=t.neg(div(prod(two,dd),m(4)))
        factor=m(Fr(1,2))
    else:
        aa=prod(im,m(Fr(1,2)),tau(4,-1))
        cc=dd=prod(omega(8),m(Fr(1,2)),tau(4,-1))
        sqplus=div(prod(t.addm(m(1),im),m(Fr(-1,4)),tau(2,-1)),prod(two,cc))
        y=t.addm(m(1),im)
        ap=bp=div(t.neg(prod(im,tau(8,-3))),prod(m(2),omega(16)))
        qp=prod(ap,two)
        f32=div(t.neg(prod(im,tau(16,-7))),prod(m(2),omega(32)))
        u0=div(t.addm(m(2),two),prod(t.addm(m(1),im),cc))
        rr=prod(m(Fr(-1,4)),tau(2,-1))
        alt=div(prod(two,cc,t.addm(m(1),t.neg(im))),prod(m(4),rr))
        factor=prod(omega(16),m(Fr(1,2)),tau(8,-1))
    assert t.eq(div(y,prod(bp,qp)),div(alt,prod(ap,factor)))
    # Common root of delta sigma(delta) divided by sqrt(3)
    z0=div(prod(Z0,aa,sqplus,exact(R)),prod(m(3),two))
    offset=t.offset(two,2,2,ori)
    wm=prod(two,tau(8)) if p==7 else div(prod(omega(16),tau(8,-1)),two)
    om=t.offset(wm,Fr(119,215),8,ori)
    def radical(x,n,o):
        return prod(power(m(x),Fr(1,n)),t.rootunity(Fr(o*pow(ori,-1,n),n)))
    a2=radical(2,4,offset)
    am=radical(Fr(119,215),16,om)
    a3=t.root(m(3))
    assert t.eq(power(a2,2),two) and t.eq(power(am,2),wm)
    if flip&1:a2=t.neg(a2)
    if flip&2:am=t.neg(am)
    if flip&4:a3=t.neg(a3)
    k=prod(a2,am,a3,f32)
    assert t.eq(power(div(k,qp),2),prod(m(3),cc)),(p,out(power(div(k,qp),2)),out(prod(m(3),cc)))
    U=prod(D0,u0)
    common=div(prod(z0,y,k),prod(bp,qp,U))
    v,j=(-1,-7) if p==7 else (-1,-60)
    ratio=div(act(t.root(U),v,j),t.root(U))
    if p==7:ratio=prod(ratio,act(n0,v,j))
    if not flip:print('p',p,'D Z U bridge local',*[out(w) for w in (D0,Z0,U,common,ratio)],flush=True)
    return t.sign(ratio,common)
def bridge(mask=0x731f):
    D=delta(i,R,S,mask)
    other=delta(-i,R,-S,mask)
    Z=(D*other/(215*r*(1+r))).sqrt(3)
    assert Z is not None
    return D,Z
if __name__=='__main__':
    D,Z=bridge()
    print('signs',local(7,D,Z),local(43,D,Z))
