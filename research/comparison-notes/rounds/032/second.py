from artinsum import *
from rational import PLACES,k2,dyad,kodd
def recipe():
    pairs=[(Q(t),w) for t,w in zip('1/3 1/5 2/5 1/7 2/7 3/7 1/17 5/17 1/43 3/43 8/43'.split(),[2,3,2,2,3,1,3,1,1,2,3])]
    mon=ir.rational_vector
    st=[(2*w,mon(t),mon(1-t)) for t,w in pairs]
    val=np.outer(mon(mu),mon(540))*2
    diff=(val-sum(w*np.outer(x,y) for w,x,y in st))%8
    assert not np.any((diff-diff.T)%8) and not np.any(diff.diagonal()%2)
    swaps=[(i,j,int(diff[i,j])//(1+(i==j))) for i in range(9) for j in range(i+1) if diff[i,j]]
    for i,j,w in swaps:
        diff[i,j]-=w;diff[j,i]-=w
    assert not np.any(diff%8)
    return swaps,(),st
def contraction(p,frame=0,ori=1):
    small=p in [2,3]
    if small:
        G=lift_matrices(p,frame,next(g for g,k,f,o,r in __import__('rational').variants(p,(-1,1)) if f==frame))
    else:
        t=Place(p);ori=t.ori;B0=PLACES[p][1]
        def mat(v,k):
            h=pow(p,v,1024)
            g=mul(mul(inv(B0,1024),(h,2*k*h%1024,0,1),1024),B0,1024)
            return tuple((-a if g[3]%4==3 else a)%1024 for a in g)
        G=[mat(1,0),mat(0,1)]
    def kapp(x):
        if p==2:return [k2(Q(x),g)*ori for g in dyad]
        return np.array(kodd(Q(x),p,PLACES[p][0]))*ori
    M=np.vstack([sym(g,1024)-I for g in G])
    b=np.zeros((len(G),5),dtype=np.int64)
    b[:,0]=np.array(kapp(-119))+2*np.array(kapp(64715))
    b[:,2]=4*np.array(kapp(Q(96,215)))
    b[:,4]=2*np.array(kapp(540))
    sol=solve_many(M,b.reshape(-1,1)%8,8) if small else solve_many(M,(16*b).reshape(-1,1)%128,128)
    assert sol is not None,(p,frame,ori,b)
    w=sol[:,0]*(16 if small else 1)
    assert not np.any((M@w-16*b.ravel())%128)
    F4=16*np.array(kapp(540))
    q=(-(M//2@w).reshape(len(G),5))%128
    q[:,4]=(q[:,4]+F4)%128
    assert not np.any(q[:,3:]%64)
    if p==2:assert not np.any(q[2,3:])
    corr=[int(np.array(rec(p,x))@q[:,i])%128 for i,x in [(3,Q(30)),(4,mu)]]
    row=sum(np.array(rec(p,x))@(M//2)[i::5] for i,x in [(3,Q(30)),(4,mu)])
    subtotal=sum(corr)
    if not small:
        print('p',p,'v',w.tolist(),'q3 q4',corr)
        for j in range(2//t.e):
            roots,(v,k),o=t.basis(j)
            # Normalize the 540 root to the same canonical log used by kapp.
            v540=ir.rational_vector(540)
            r540=t.prodall(*(t.powm(r,int(n)) for r,n in zip(roots,v540)))
            shift=t.offset(r540,540,8,ori)
            a=A if j else (1,0,0,1)
            g=mul(mul(inv(a,1024),mat(v,k),1024),a,1024)
            l=sym(inv(a,1024),1024)
            vw=l@(w+j*np.array([0,0,64,0,0]))%128
            tr=(sym(g,1024)-I)[3]
            assert not np.any(tr%8)
            tr//=8
            val,chars=t.primitive(roots,v,k,recipe=recipe())
            # Change the second slot root back by -shift.
            mm=dot(ir.rational_vector(mu),chars)%8
            val=(4*val-32*pow(p,v,8)*shift*mm)%128
            loc=int(tr@vw)%128
            row+=tr@l
            subtotal+=val-loc
            print('place',j,'F',val,'tv',loc,'q',(val-loc)%128)
        print('subtotal',subtotal%128)
    coeff=solve_many(M.T,row[:,None],128)
    assert coeff is not None and not np.any((M.T@coeff-row[:,None])%128)
    return subtotal%128
if __name__=='__main__':
    total=0
    for p in [2,3]:
        out={contraction(p,frame,ori) for frame in (0,1) for ori in range(1,32,2)}
        print('small',p,out)
        assert len(out)==1
        total+=out.pop()
    for p in [5,7,17,43]:total+=contraction(p)
    assert total==384
    print('119 total',total%128)
