from zlift import *
from lift import offs
B=verify_global()
J,V0=build(B)
def read(g,k):
    h=tuple(x%32 for x in g)
    b=(B[h][:,9]+trans(k-eps(h))[:,9])%32
    z=(b+4*np.array(weights)*(Cz@np.r_[(det(g,64)-1)//2,R@k]))%32
    u=J[h]
    assert np.array_equal(u%[8,32,16,32,8],z%[8,32,16,32,8]),(g,k,u,z)
    d=k[:3]-V0[h][1]
    assert not np.any(d%[2,8,8])
    z[[1,3]]=u[[1,3]]+32*sum(d//steps)
    return 2*z%128
def values(p,G,K,r=1):
    A=np.vstack([sym(g,128)-np.eye(5,dtype=np.int64) for g in G])
    v=np.concatenate([read(g,k) for g,k in zip(G,K)])
    if p==2:
        v[4::5]-=8*r*np.array([0,1,2,0])
    x=solve_many(A,v[:,None],64)
    assert x is not None,(p,G,K,v)
    y=(v-A@x[:,0])%128
    assert not np.any(y%64)
    if p==2:return 0
    F=y[:5]//64
    if not p:return int(F[1]^F[3])
    I=y[5:]//64
    out=0
    for a,j in ((-15,1),(-15351,3)):
        f,i=kodd(a,p,PLACES[p][0])
        out^=int((F[j]*i+I[j]*(f+p//2*i))%2)
    return out
def local(p):
    W,gs,ks=local_data(p)
    if p==0 or p==2:
        hits=[]
        for G,K,fr,r,o in variants(p,(-1,1)):
            if fr:continue
            if not all(not np.any((k[:3]-V0[tuple(i%32 for i in g)][1])%[2,8,8]) for g,k in zip(G,K)):continue
            if not p:G=[(-1,0,0,1)]
            for a,b in it.product((0,4),repeat=2):
                extra=np.array([0,a,b,0,0,0])
                KK=K+np.array([det(g,64)-1 for g in G])[:,None]*extra
                hits.append(values(p,G,KK%32,r))
        assert hits and set(hits)=={0}
        print(p,len(hits),set(hits))
        return hits[0]
    r=1 if p in (7,17) else 31
    G=[mul(mul(inv(W,128),g,128),W,128) for g in gs]
    G=[tuple((-x if g[3]%4==3 else x)%128 for x in g) for g in G]
    K=(r*ks*np.array([1,-1,1,1,1,1])+np.array([p-1,0])[:,None]*np.array([*offs[p],0,0,0]))%32
    val=values(p,G,K)
    assert val==int(p==43)
    print(p,val)
    return val
print('z proxy',sum(local(p) for p in [3,5,7,17,43,0,2])%2)
