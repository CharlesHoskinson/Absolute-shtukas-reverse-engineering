from places import *
def span(basis):
    out={0}
    for b in basis:out|={v^b for v in out}
    return out
def mask(v):return sum((y%2)<<i for i,y in enumerate(v[:14]))
def data(E,ph,p):
    gs,ds,B=system(p,1)
    assert ds==system(p,1,1<<16)[1] or not p
    assert B==system(p,1,1<<16)[2]
    print('p',p,'diagonal',[d if d<1<<20 else 0 for d in ds])
    for s,o,x in configs(p,ph):
        def values(x):return [z for y in x for z in E(y)[0]]
        V=values(x)
        M=columns(p,o)
        def residual(v):return [dot(r,v)%32 for r in B]
        for i,step,mod in [(1,2,8),(2,8,32),(3,8,32),(4,2,8)]:
            for k in range(1,mod//step):
                shifted=[]
                for y in x:
                    z=list(y)
                    z[i]=(z[i]+(ir.determinant(y[0])-1)*step*k)%mod
                    shifted.append(z)
                assert residual(values(shifted))==residual(V)
        if p==17:
            assert ds[2]==4 and residual(V)[2]%16==8
            print('17 uncorrected row',B[2],V,'divided residue',residual(V)[2])
        yield V,M
def check():
    ref,elem,pr,E=build()
    ph=ir.quadratic_phases()
    eq=equations(E,ph)
    A=[list(r[:-1]) for r in eq];b=[r[-1] for r in eq]
    L,d,R=diagonalize(A,4)
    t=[dot(r,b)%4 for r in L]
    assert d==[1]*3+[2]*9+[4]*16 and all(y%k==0 for y,k in zip(t,d))
    x=[dot(r,[y//k for y,k in zip(t,d)])%4 for r in R]
    assert x==[0,2,1,0,0,1,0,0,1,0,0,1,0,0,0,3,1,0,0,0,0]
    directions=[[a*(4//k)%4 for a in v] for v,k in zip(zip(*R),d) if k>1]
    # Each of the last seven variables is read modulo two.
    assert 9+2*9-7==20
    K=span(map(mask,directions))
    I=span(pair_mask(*z) for z in [(-1,1),(1,-1),(25585,1),(1,1290),(1290,25585),(1,-714),(-510,1)])
    c1,c2=pair_mask(1,-1190),pair_mask(-34,1)
    assert len(I)==128 and len(K)==512 and K==span([*I,c1,c2]) and mask(x) not in K
    print('base pair',squareclass(mask(x)&127),squareclass(mask(x)>>7))
    for i in range(4):
        y=mask(x)^((i&1)*c1)^((i>>1)*c2)
        w=min(y^z for z in I)
        print('C1 C2',i&1,i>>1,'representative',squareclass(w&127),squareclass(w>>7),'714 119', (i&1)^(i>>1),i>>1)
    checked=0
    for p in PLACES:
        gs,M=matrix(p,1,1<<12)
        # Solve M(v+32h)=0 directly for each affine generator at precision 4096.
        U0,d0,W=diagonalize([[z%128 for z in row] for row in M],128)
        for V,C in data(E,ph,p):
            for a in [x]+[[(i+j)%4 for i,j in zip(x,k)] for k in directions]:
                v=[(b+dot(r,a))%32 for b,r in zip(V,zip(*C))]
                rhs=[-dot(r,v) for r in M]
                assert all(z%32==0 for z in rhs)
                b=[dot(r,[z//32 for z in rhs])%128 for r in U0]
                assert all(y%k==0 for y,k in zip(b,d0))
                h=[dot(r,[y//k for y,k in zip(b,d0)]+[0]*5)%128 for r in W]
                assert all(dot(r,[a+32*y for a,y in zip(v,h)])%4096==0 for r in M)
                checked+=1
    print('direct solves',checked)
    assert checked==228
if __name__=='__main__':check()
