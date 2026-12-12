"""AT-1 Artin evaluations of the restricted cochain at 5 and 17."""
from math import lcm
from defect import bit, ell, vee, np, mul, det
from local import coords, powpair, Tame
from rank import A as BASIS

def phase(p):
    tm=Tame(p)
    one=tm.one
    mul0=tm.mul
    power=tm.pow
    omega=power(tm.H,tm.zt)
    it=power(omega,2)
    i=power(it,-1 if p==5 else 1)
    sqrt2=tm.add(omega,power(omega,-1))
    def div(a,b):return mul0(a,power(b,-1))
    def sign(a):
        assert a in (one,(p-1,0))
        return int(a!=one)
    if p==5:
        # Leading coefficients of a,b,c,d after removing half-nome^{-1/4}.
        a=b=div(i,(2,0))
        c=d=div(omega,(2,0))
        root_u=div(a,c)
        root_t=mul0(sqrt2,div(d,c))
        x=sign(power(root_t,4))
        y=sign(power(root_u,4))
        assert x==y==1
        n1=div(tm.add((2,0),root_t),tm.add(one,i))
        # Inverse Frobenius on sqrt(n1) acts by exponent 125.
        j1=sign(div(power(n1,63),root_u))
        j2=0
        # Fourth root of e/2 is sqrt(1/c), exponent 1/8 in the half-nome.
        high=mul0((p-1,0),power(c,-62))
    else:
        a=it
        b=mul0(it,sqrt2)
        c=one
        d=(2,0)
        x=y=0
        n1=div(tm.add(one,power(i,3)),tm.add(one,i))
        j1=sign(power(n1,8))
        j2=sign(power((2,0),8))
        high=one
    q=next(j for j in range(4) if power(i,j)==high)
    print('E8 coefficients a,b,c,d',a,b,c,d,'i',i,'sqrt2',sqrt2)
    out=j1^(x*y)^j2^(q//2)
    print('j1,reverse,j2,quartic,J',j1,x*y,j2,q,out)
    return i[0],it[0],out

def delta_row(p,ii,it,prec):
    m=p**prec
    def lift_root(n,d,r):
        assert (d*r*r-n)%p==0
        mod=p
        while mod<m:
            mod*=mod
            r=(r-(d*r*r-n)*pow(2*d*r,-1,mod))%mod
        return r%m
    i=lift_root(-1,1,ii)
    # X = sqrt(25585) at both places. Write sqrt(1290) as R0+R1 X.
    if p==5:
        R0,R1=0,lift_root(258,5117,it*pow(4,-1,p)%p)
        coeff=384*it%p
        tame=43*pow(1536,-1,p)%p
    else:
        R0,R1=lift_root(1290,1,-215*pow(4,-1,p)%p),0
        coeff=860%p
        tame=7*pow(3440,-1,p)%p
    assert (coeff*coeff*tame-25585//p)%p==0
    assert (R0*R0+25585*R1*R1-1290)%m==0
    def order(n):
        if n==0:return prec
        v=0
        while n%p==0:n//=p;v+=1
        return v
    vals=[];mask=0
    for j,col in enumerate(BASIS):
        den=lcm(*(v.denominator for v in col))
        z=[int(v*den) for v in col]
        a,b,c,d=[(z[k]+i*z[k+1])%m for k in (0,2,4,6)]
        u=(a+b*R0+25585*d*R1)%m
        v=(c+b*R1+d*R0)%m
        exp=min(2*order(u),2*order(v)+1)
        assert exp<2*prec
        w=exp//2
        lead=(v*coeff if exp%2 else u)//p**w
        lead=lead*pow(tame,-w,p)%p
        vd=order(den)
        lead=lead*pow(tame,vd,p)*pow(den//p**vd,-1,p)%p
        assert lead
        vals.append((exp-2*vd,lead))
        mask |= int(pow(lead,(p-1)//2,p)!=1)<<j
    return mask,vals

def run(p):
    G,K,r,v,k=coords(p)
    a,c=powpair(G[0],K[0],v)
    b,d=powpair(G[1],K[1],k)
    g=mul(a,b,128);x=(c+det(a,32)*d)%32
    assert tuple(t%4 for t in g)==(1,0,0,1)
    e=bit(ell(g,x)-vee(g,x))
    for j,step in enumerate((2,8,8,1,1,1)):
        t=x.copy();t[j]=(t[j]+(p-1)*step)%32
        assert bit(ell(g,t)-vee(g,t))==e
    print('p,g,K,bit(L-v)',p,g,x.tolist(),e)
    ii,it,J=phase(p)
    row,vals=delta_row(p,ii,it,128)
    assert (row,vals)==delta_row(p,ii,it,256)
    print('twice half-nome valuation and residue',vals)
    print('p,delta mask,h_H',p,hex(row),e^J)
    return row,e^J

if __name__=='__main__':
    a,b=run(5);c,d=run(17)
    print('sum mask,constant',hex(a^c),b^d)
