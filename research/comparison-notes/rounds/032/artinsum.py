from primitive import *
from rational import rec, lift_matrices, evaluate, I, local_data, verify_global, sym, solve_many, mul, inv, eps, trans, np, det
A=(1,0,2,1)
def main():
    B=verify_global()
    def beta(g,k):
        return (B[tuple(x%32 for x in g)]+trans(k-eps(g)))[:,9]%32
    ka=np.array([0,1,0,0,0,0])
    xa=2*beta(A,ka)%32
    print('shear X',xa)
    total=0
    for p in [5,7,17,43]:
        t=Place(p)
        _,gs,par=local_data(p)
        B0=__import__('rational').PLACES[p][1]
        def mat(v,k):
            h=pow(p,v,256)
            g=mul(mul(inv(B0,256),(h,2*k*h%256,0,1),256),B0,256)
            return tuple((-a if g[3]%4==3 else a)%256 for a in g)
        G=[mat(1,0),mat(0,1)]
        roots,word,o=t.basis(0)
        K=(t.ori*par*np.array([1,-1,1,1,1,1])+np.array([p-1,0])[:,None]*np.array([*o,0,0,0]))%32
        assert evaluate(p,G,K,B)[0]
        M=np.vstack([sym(g,256)-I for g in G])
        b=np.vstack([beta(g,k) for g,k in zip(G,K)])
        w=solve_many(M,(2*b%32).reshape(-1,1),32)[:,0]
        q=(b-(M//2@w).reshape(2,5))%32
        assert not np.any(q%16)
        corr=[int(np.array(rec(p,x))@q[:,i])%32 for i,x in [(3,Q(30)),(4,mu)]]
        row=sum(np.array(rec(p,x))@(M//2)[i::5] for i,x in [(3,Q(30)),(4,mu)])
        subtotal=sum(corr)
        print('p',p,'v',w.tolist(),'q3 q4',corr)
        for j in range(2//t.e):
            roots,(v,k),o=t.basis(j)
            h=mat(v,k)
            a=A if j else (1,0,0,1)
            g=mul(mul(inv(a,256),h,256),a,256)
            l=sym(inv(a,256),256)
            vw=l@(w+j*xa)%32
            assert g[2]%4==0
            tr=(sym(g,256)-I)[3]
            assert not np.any(tr%8)
            tr//=8
            val,chars=t.primitive(roots,v,k)
            loc=int(tr@vw)%32
            row+=tr@l
            subtotal+=val-loc
            print('place',j,'word',v,k,'g',g,'F',val,'tv',loc,'q',(val-loc)%32)
        coeff=solve_many(M.T,row[:,None],32)
        assert coeff is not None and not np.any((M.T@coeff-row[:,None])%32)
        total+=subtotal
        print('subtotal',subtotal%32)
    assert total%32==0
    print('total',total%32)
if __name__=='__main__':main()
