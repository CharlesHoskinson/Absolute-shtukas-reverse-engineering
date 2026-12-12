from pathlib import Path
import sys
from fractions import Fraction as Q
from functools import lru_cache
from flint import fq_default_ctx
base=Path(__file__).resolve().parents[2]
for pth in ('brox/37858588/computations/CP-IR02','brox/ad742051/computations/CP-A43','rounds/030'):
    sys.path.insert(0,str(base/pth))
import check_primitive as ir
from artin import Tame
mu=Q(119,215)
def terms():
    E=ir.E;add=ir.add;neg=lambda a:ir.scale(-1,a)
    for arg,coeff in ir.STEINBERG_TERMS:
        if arg=='u':a,b=E[7],add(ir.rational_vector(mu),neg(E[8]))
        elif arg=='r':a,b=add(E[0],E[7]),E[8]
        else:a,b=ir.rational_vector(arg),ir.rational_vector(1-arg)
        for w,(x,y) in zip(coeff,[(a,b),(neg(a),add(E[0],b,neg(a))),(neg(b),add(E[0],a,neg(b)))]):
            if w:yield w,x,y
def dot(a,b):return sum(x*y for x,y in zip(a,b))
class Place(Tame):
    def __init__(self,p):
        super().__init__(p)
        self.e=2 if p in (5,43) else 1
        self.ori=31 if self.e==2 else 1
        self.zg,self.ig,self.s2g,_=self.orientation(self.ori)
        self.sqrt2=self.unit(self.s2g)
        fld=fq_default_ctx(p,16)
        h=self.H[0]+self.H[1]*fld(self.n).sqrt()
        assert h**(self.N//(p-1))==self.G
        self.hh=h.sqrt().sqrt().sqrt()
        self.proj=(p**16-1)//(8*self.N)
        step=self.hh**self.proj;v=fld(1)
        self.ll={}
        for j in range(self.N*8):
            self.ll[v]=j;v*=step
        assert len(self.ll)==self.N*8
    def subunit(self,x,other):
        # Leading monomial of 1-x, where 1-x^8=other.
        v,j=x
        if v>0:return self.unit(0)
        if v<0:return self.neg(x)
        assert (j*8).denominator==1
        z=1-self.hh**(int(j*8)%(8*self.N))
        if z.is_zero():
            assert other[0]>0
            return self.quot(other,self.mono(8))
        return self.unit(Q(self.ll[z**self.proj],8))
    def prodall(self,*args):
        v,j=map(sum,zip(*args))
        return Q(v),Q(j)
    def unity(self,n,a=1):
        return self.rootunity(Q(a*pow(self.ori,-1,n),n))
    def rad(self,x,n,o=0):return self.prod(self.powm(self.mono(x),Q(1,n)),self.unity(n,o))
    def basis(self,second):
        m=self.mono;div=self.quot;powm=self.powm;prod=self.prodall
        o2=self.offset(self.sqrt2,2,2,self.ori)
        if self.e==1:
            wl=self.unit(-self.zg)
            wm=(Q(1,8),Q(self.s2g))
            hm=self.neg(self.sqrt2)
            if second:
                wl=prod(wl,self.unity(8))
                hm=div(powm(wm,4),hm)
        else:
            assert not second
            wl=Q(1,8),Q(-self.zg+self.s2g)
            wm=Q(-1,8),Q(self.N,16)-self.s2g
            hm=Q(-1,4),Q(self.N,2)-m(2)[1]
        # lambda-inverse offset relative to unreduced negative log
        can=powm(m(Q(96,215)),Q(-1,8))
        ol=next(j for j in range(8) if self.eq(wl,prod(can,self.unity(8,j))))
        om=self.offset(wm,mu,8,self.ori)
        lam16=prod(powm(can,Q(1,2)),self.unity(16,ol))
        assert self.eq(powm(lam16,2),wl)
        u8=powm(prod(self.unity(16),lam16),-1)
        z8=powm(hm,Q(1,4))
        roots=[self.unity(16),self.rad(2,8,o2),self.rad(3,8),self.rad(5,8),self.rad(7,8),None,self.rad(43,8),u8,z8]
        roots[5]=div(prod(wm,powm(roots[1],5),roots[2]),prod(powm(u8,2),roots[4]))
        for j,n in enumerate([-1,2,3,5,7,17,43]):
            assert self.eq(powm(roots[j],8),m(n))
        r=powm(wl,-4);assert self.eq(r,self.neg(powm(u8,8)))
        z=powm(hm,2)
        ar=prod(m(Q(5,12)),r)
        def plus(x,norm):
            t=self.addm(m(1),x)
            return t if t else div(m(norm),self.addm(m(1),self.neg(x)))
        assert self.eq(z,plus(self.neg(r),mu))
        y=prod(plus(r,mu),powm(div(plus(self.neg(ar),Q(119,129)),plus(ar,Q(119,129))),10),m(Q(1,5**20)))
        v=self.e*y[0];assert v.denominator==1
        j=y[1]%(self.N)
        assert j%(self.p+1)==0
        k=self.e*(int(v)*((self.p-1)//2)-int(j)//(self.p+1))
        return roots,(int(v),k),(o2,ol,om)
    def primitive(self,roots,v,k,detail=False,recipe=None):
        swaps,ms,st=(ir.X_TERMS,ir.M_TERMS,terms()) if recipe is None else recipe
        n=self.N;chi=pow(self.p,v,32)
        def phase(x,y):
            z=self.act(x,v,k)
            assert z[0]==y[0]
            j=(z[1]-y[1])*8/n
            assert j.denominator==1,(self.p,x,y,j)
            return int(j*self.ori)%8
        def combine(vec):
            return self.prodall(*(self.powm(x,e) for x,e in zip(roots,vec)))
        chars=[phase(x,x) for x in roots]
        swap=4*sum(w*chars[i]*chars[j] for i,j,w in swaps)
        M=0
        for i,w in ms:
            t=self.root(roots[i]);d=(self.act(t,v,k)[1]-t[1])*16/n
            assert d.denominator==1
            M+=2*pow(chi,-1,16)*int(d*self.ori)*w
        stein=[]
        for w,x,y in st:
            left=combine(x);right=combine(y)
            a,b=phase(left,left),phase(right,right)
            h=[self.powm(self.subunit(self.prod(left,self.unity(8,j)),self.powm(right,8)),Q(1,8)) for j in range(8)]
            err=self.quot(right,self.prodall(*h))
            assert self.eq(self.powm(err,8),self.unit(0))
            h[0]=self.prod(h[0],err)
            ts=[phase(h[j],h[(chi*j+a)%8]) for j in range(8)]
            assert sum(ts)%8==b
            stein.append(4*w*(chi*dot(range(8),ts)+a*b))
        if detail:print('chars',chars,'X,M,S',swap%32,M%32,sum(stein)%32)
        return (swap+M+sum(stein))%32,chars
if __name__=='__main__':
    ir.check_tensor()
    for p in [5,7,17,43]:
        t=Place(p)
        for j in range(2//t.e):
            roots,word,o=t.basis(j)
            print(p,j,word,o,t.primitive(roots,*word,True))
