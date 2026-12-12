from local import *
from tame import TameField, multiply as mul, power as pw, divide, LAMBDA,MU,Q
from collections import Counter
def groups(p,s,k):
    gs,ds,B=system(p,s)
    C=columns(p,k)
    return gs,B,tuple(tuple(dot(r,v)%32//8 for v in C) for r in B)
def configs(p,ph):
    if not p:
        g=(63,0,0,1)
        l,m=ph[tuple(x%16 for x in g)][:2]
        for sign in (0,1):
            yield 1,1,[(g,0,l,m,2*sign,0,sign)]
        return
    f=TameField(p)
    s=1
    for o in ([1] if p in (7,17) else [31]):
        gs=c.marked_generators(p,s)
        D=f.sqrt_two(o)
        o2=f.exact_offset(D,2,2,o)
        if p==3:
            wl=divide(mul(f.zeta(8,1),(Q(-1,8),0)),D)
            wm=f.rational(1)
        elif p in (7,17):
            wl=pw(f.zeta(8,o),-1)
            wm=mul(D,(Q(1,8),0))
        else:
            wl=divide(mul(D,(Q(1,8),0)),f.zeta(8,o))
            wm=divide(mul(f.zeta(16,1),(Q(-1,8),0)),D)
        assert f.equal(pw(wl,8),pw(f.rational(LAMBDA),-1)) and f.equal(pw(wm,8),f.rational(MU))
        ol0=-f.exact_offset(pw(wl,-1),LAMBDA,8,o)%8
        om0=f.exact_offset(wm,MU,8,o)
        pairs=[(ol0,om0)]
        print('offsets',p,o,o2,ol0,om0)
        for ol,om in pairs:
            loc=c.apply_offsets(gs,c.base_phases(p),o,(o2,ol,om,0,0,0),ph)
            if loc is None:continue
            def radical(x,j,d=2):return mul(pw(f.rational(x),Q(1,d)),pw(f.zeta(d,o),j))
            r=radical(LAMBDA,-ol)
            ss=radical(MU,om)
            assert f.equal(r,pw(wl,-4)) and f.equal(ss,pw(wm,4))
            for sign in (0,1):
                S=radical(15,sign)
                i=f.zeta(4,o)
                def norm(x,y,b):
                    x=f.rational(x)
                    u=f.add(x,y)
                    if u is None:u=divide(f.rational(b),f.add(x,f.negate(y)))
                    assert u is not None
                    return pw(u,Q(1,2))
                R=[norm(160,mul(f.rational(215),ss),15),norm(Q(6,5),mul(f.rational(Q(215,20)),i,r,ss),30),norm(1,i,2)]
                roots=[S,mul(S,f.sqrt_two(o)),f.sqrt_two(o)]
                out=[]
                for j,(g,h) in enumerate(zip(gs,loc)):
                    def act(x):return f.action(x,1-j,j)
                    a,b,t,e=chars(g)
                    def bit(x,y,z):
                        target=divide(act(y),x) if z else x
                        assert f.equal(pw(act(x),2),pw(target,2))
                        return f.offset(act(x),target,2,o)
                    u,v,w=[bit(x,y,z) for x,y,z in zip(R,roots,[e,a^b^e,b])]
                    n=(o*tame_log(15,p)[j]+(p-1)*(1-j)*sign)%8
                    out.append((tuple(x%64 for x in g),h[0]%8,h[1],h[2],n,u,v^w^(e*t)))
                yield s,o,out
def equations(E,ph):
    eq=[]
    for p in PLACES:
        counts=Counter()
        for s,o,x in configs(p,ph):
            gs,B,C=groups(p,s,o)
            assert all(tuple(t%64 for t in g)==y[0] for g,y in zip(gs,x))
            V=[z for y in x for z in E(y)[0]]
            rhs=tuple(-dot(r,V)%32 for r in B)
            assert all(y%8==0 for y in rhs),(p,s,o,rhs,x)
            rows=tuple(tuple((z*o)%4 for z in r)+(y*o%32//8,) for r,y in zip(C,rhs))
            counts[rows]+=1
            print("case",p,s,o,x[0][1:],tuple(r[-1] for r in rows))
        print('place',p,'variants',sum(counts.values()),'systems',len(counts))
        for rows,n in counts.items():
            print(n,[''.join(map(str,r)) for r in rows if any(r)])
        assert len(counts)==1
        eq.extend(next(iter(counts)))
    return eq
def project(eq):
    A=[list(r[:-1]) for r in eq];b=[r[-1] for r in eq]
    L,ds,R=diagonalize(A,4)
    t=[dot(r,b)%4 for r in L]
    print('pivots',ds,'targets',t)
    assert all(y%d==0 for y,d in zip(t,ds))
    x=[dot(r,[y//d for y,d in zip(t,ds)])%4 for r in R]
    assert all(dot(r,x)%4==y for r,y in zip(A,b))
    def mask(v):return sum((y%2)<<i for i,y in enumerate(v[:14]))
    def space(xs):
        s={0}
        for a in xs:s|={j^a for j in s}
        return s
    K=space(mask(v) for v,d in zip(zip(*R),ds+[4]*21) if d==4)
    stable=[(-1,1),(1,-1),(25585,1),(1,1290),(1290,25585),(1,-714),(-510,1)]
    I=space(pair_mask(*pair) for pair in stable)
    J=space([*I,pair_mask(1,-1190),pair_mask(-34,1)])
    print('solution',x,mask(x),'dimension',len(K).bit_length()-1,'stable subset',I<=K,'I5 equal',K==J)
    print('reps',[(squareclass(i&127),squareclass(i>>7)) for i in sorted({min(j^k^mask(x) for j in I) for k in K})][:15])
if __name__=='__main__':
 ref,elem,prod0,E=build()
 ph=ir.quadratic_phases()
 project(equations(E,ph))
