from binary import *
from artin import Tame, powpair, matgen
from tame import evaluate

def coords(p):
    tm=Tame(p)
    r=1 if p in (7,17) else 31
    zg,ig,s2g,_=tm.orientation(r)
    o2=tm.offset(tm.unit(s2g),2,2,r)
    if p in (7,17):
        wl=tm.unit(-zg)
        wm=(Fraction(1,8),Fraction(s2g))
    else:
        wl=(Fraction(1,8),Fraction(-zg+s2g))
        wm=(Fraction(-1,8),Fraction(tm.N,16)-s2g)
    can=tm.powm(tm.mono(Fraction(96,215)),Fraction(-1,8))
    ol=next(j for j in range(8) if tm.eq(wl,tm.prod(can,tm.rootunity(Fraction(j*pow(r,-1,8),8)))))
    om=tm.offset(wm,Fraction(119,215),8,r)
    G=matgen(p,1)
    K=(r*local_data(p)[2]*np.array([1,-1,1,1,1,1])+np.array([p-1,0])[:,None]*np.array([o2,ol,om,0,0,0]))%32
    print('root offsets',p,r,o2,ol,om,flush=True)
    assert allowed(p,G,K)
    L,v=kodd(Fraction(119,215),p,PLACES[p][0])
    return G,K,r,v,v*((p-1)//2)-L

def read(p,G,K,r,v,k,verbose=False):
    # recover rational torsion coboundary and evaluate it at Artin
    mod=8192
    G2=[]
    B=PLACES[p][1]
    for h in [(p,0,0,1),(1,2,0,1)]:
        g=mul(mul(inv(B,mod),h,mod),B,mod)
        G2.append(tuple((-x if g[3]%4==3 else x)%mod for x in g))
    assert [tuple(x%128 for x in g) for g in G2]==G
    D=np.vstack([sym(g,mod)-I for g in G2])
    z=np.concatenate([zval(g,a) for g,a in zip(G,K)])
    if p==7:z[-5:]+=4*np.array([0,0,0,4,1])
    b=64*z[:,None]%2048
    vals=solve_many(D,b,2048)
    assert vals is not None and not np.any((D@vals-b)%2048)
    g1,k1=powpair(G[0],K[0],v);g2,k2=powpair(G[1],K[1],k)
    g=mul(g1,g2,128);a=(k1+det(g1,32)*k2)%32
    h=(pow(p,v,mod),2*pow(p,v,mod)*k%mod,0,1)
    ga=mul(mul(inv(B,mod),h,mod),B,mod)
    ga=tuple((-x if ga[3]%4==3 else x)%mod for x in ga)
    assert tuple(x%128 for x in ga)==g
    trow=(sym(ga,mod)-I)[3]
    coef=solve_many(4*D.T,trow[:,None],mod)
    assert coef is not None and not np.any((4*D.T@coef-trow[:,None])%mod)
    e=int((trow@vals)[0])
    assert (e-4*64*int(z@coef[:,0]))%mod==0
    assert e%64==0
    T=(e//64-(4*h[1]**2 if p==7 else 0))%128
    assert T%32==zval(g,a)[3]
    w=(int(lift(g,a)[3])+32*int(kodd(3,p,PLACES[p][0])[0]%2*(v%2)))%64
    assert w%32==T%32
    if verbose: print('raw',p,g,a.tolist(),'w,T',w,T,'linear cert',list(map(int,coef[:,0]%32)))
    return (w-T)//32%4
if __name__=='__main__':
 for p in (5,7,17,43):
    G,K,r,v,k=coords(p)
    chars,c,fs,tbl=evaluate(p)
    val=read(p,G,K,r,v,k,True)
    print('local adjusted',p,(val-tbl[0])%4)
    for j,d in enumerate([2,8,8,1,1,1]):
        K1=K.copy();K1[0,j]=(K1[0,j]+(p-1)*d)%32
        val1=read(p,G,K1,r,v,k)
        print('offset effect',p,j,(val1-val)%4)
        assert (val1-val)%4==({5:2,7:1,17:0,43:1}[p] if j in (3,5) else 2 if j==1 and p in (7,43) else 0)
    assert (val-tbl[0])%4=={5:2,7:0,17:1,43:1}[p]
    # possible offsets x of actual mu root matching its character at Artin
    g1,k1=powpair(G[0],K[0],v);g2,k2=powpair(G[1],K[1],k)
    a=(k1+det(g1,32)*k2)%32
    assert (a[3]+a[5])%4==0
    A0=sum(i*j for i,j in zip(chars,[0,0,-1,1,1,-1]))%4
    xs=[x for x in range(4) if (r*(A0+(c-1)*x)-a[2])%4==0]
    assert xs
    for x in xs:
        for y in range(4):
            assert (tbl[4*x+(y*pow(r,-1,4))%4]-tbl[0]-y*{5:2,7:1,17:0,43:1}[p])%4==0
    print('mu offsets',xs,'lambda high bit',a[1]//16)
