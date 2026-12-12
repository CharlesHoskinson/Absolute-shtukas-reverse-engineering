from binary import *
from functools import lru_cache
M=np.array([4,32,32,128,16])
Id=(1,0,0,1)
@lru_cache(None)
def data(g):
    k,=section(g)
    return k,lift(g,k),sym(g,128)
def transw(d,opt):
    x,y,z=map(int,d[:3])
    assert x%2==y%8==z%8==0
    x//=2;y//=8;z//=8
    return np.array([0,0,16*(x+y+z),32*sum(a*b for a,b in zip(opt,(x,y,z))),8*y])
def trial(gens):
    # kernel translates commute, their scalar lift coefficients are odd.
    queue=[Id];nodes={Id:0}
    piv={}
    for g in queue:
        k,v,a=data(g)
        for i,h in enumerate(gens):
            l,w,b=data(h)
            j=mul(g,h,32);m,u,_=data(j)
            d=(k+det(g,32)*l-m)%32
            err=(v+a@w-u-transw(d,[1,1,1]))%M
            assert err.tolist() in ([0]*5,[0,0,0,64,0]),(g,h,err)
            r=nodes[g]^(1<<i)^((int(err[3])//64)<<30)
            for t0,entry in enumerate(mul(g,h,64)):r^=(entry//32)<<(len(gens)+3+t0)
            for j0,q in enumerate([2,8,8]):r^=((int(d[j0])//q)%2)<<(len(gens)+j0)
            for idx,(i1,i2) in enumerate(it.combinations(range(4),2)):
                r^=((g[i1]//4&1)*(h[i2]//4&1))<<(len(gens)+7+idx)
            if j not in nodes:nodes[j]=r;queue.append(j);continue
            r^=nodes[j]
            while r&((1<<30)-1):
                u=(r&((1<<30)-1)).bit_length()-1
                if u not in piv:piv[u]=r;r=0;break
                r^=piv[u]
            if r:return None
    x=0
    for u in sorted(piv):
        x|=(((piv[u]>>30)^((piv[u]&x).bit_count()))%2)<<u
    print("trial",len(queue),len(piv),x,bin(x))
    assert len(queue)==4096
    print("generator,translation,high bits",[(x>>i)&1 for i in range(11)])
    print("cups",[(i,j) for k,(i,j) in enumerate(it.combinations(range(4),2)) if (x>>(11+k))&1])
    return x,nodes

gens=[tuple(a+4*int(j==i) for i,a in enumerate(Id)) for j in range(4)]
x,nodes=trial(gens)
