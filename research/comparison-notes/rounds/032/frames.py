"""Reuse IR3's retained frames, recompute 119 in its residue arithmetic."""
from second import *
from collections import Counter
sys.path[:0]=[str(base/'brox/417f46b5/computations/CP-IR03'),str(base/'brox/37858588/computations/CP-IR01')]
import check_artin as c
from tame import power,multiply
seen={}
orig=c.aligned_term
def collect(field,gs,offsets,primitive,orientation,swap,z_sign,normal):
    p=field.p
    scale=next(s for s in (1,3) if gs==c.marked_generators(p,s))
    seen[p,scale,orientation,offsets[2]%4]=field
    return orig(field,gs,offsets,primitive,orientation,swap,z_sign,normal)
c.aligned_term=collect
c.main()
c.MATRIX_MODULUS=1024
c.matrix_power.cache_clear()
sw,_,st=recipe()
@lru_cache(None)
def calc(field,r,o,om):
    p=field.p
    z,arg=field.argument(r)
    v,k=field.artin(arg)
    roots=[power(field.rational(t),Q(1,8)) for t in ir.BASIS[:7]]+[power(field.negate(r),Q(1,8)),power(z,Q(1,8))]
    roots[0]=field.zeta(16,o)
    def vec(x):return c.vector_join(x,roots)
    h=[field.kappa(x,8,v,k,o) for x in roots]
    raw=sum(w*h[i]*h[j] for i,j,w in sw)+sum(w*field.steinberg(vec(a),vec(b),v,k,o) for w,a,b in st)
    def change(t,n):
        m=ir.rational_vector(t)
        return field.offset(multiply(power(field.rational(t),Q(1,8)),power(field.zeta(8,o),n)),vec(m),8,o),dot(h,m)%8
    x,a=change(mu,om);y,b=change(540,0)
    chi=pow(p,v,8)
    shift=chi*y*(a+(chi-1)*x)-x*b
    return v,k,(16*raw+32*shift)%128
def run(p,s,o,om,f):
    gs=c.marked_generators(p,s)
    M=np.vstack([sym(g,1024)-I for g in gs])
    def K(t):return o*np.array(c.tame_log(Q(t),p))
    X=np.zeros((2,5),dtype=np.int64)
    X[:,0]=16*K(-119)+32*K(64715)
    X[:,2]=64*K(c.LAMBDA)
    X[:,4]=32*K(540)
    w=solve_many(M,X.reshape(-1,1)%128,128)[:,0]
    assert not np.any((M@w-X.ravel())%128)
    row=np.zeros(5,dtype=np.int64)
    total=0
    for i,t in [(3,30),(4,mu)]:
        R=M[i::5]//2
        q=(16*K(540) if i==4 else 0)-R@w
        assert not np.any(q%64)
        word=np.array(c.tame_word(Q(t),p))
        row+=word@R
        total+=word@q
    r=f.marked_leads(o)[0]
    for j in range(1+(p in (7,17))):
        v,k,F=calc(f,f.negate(r) if j else r,o,om)
        g=c.matrix_product(c.matrix_power(gs[0],v),c.matrix_power(gs[1],k))
        a=A if j else c.ell.IDENTITY
        T=(sym(c.conjugate(g,a),1024)-I)[3]
        assert not np.any(T%8)
        R=(T//8)@sym(c.inverse(a,1024),1024)%128
        total+=F-R@(w+j*np.array([0,0,64,0,0]))
        row+=R
    coeff=solve_many(M.T,row[:,None],128)
    assert coeff is not None and not np.any((M.T@coeff-row[:,None])%128)
    return int(total%128)
out=Counter((p,s*o%16,run(p,s,o,m,f)) for (p,s,o,m),f in seen.items())
print('119 frames',sorted(out.items()))
assert sum(out.values())==40
assert {(p,v) for p,label,v in out}=={(5,32),(7,96),(17,64),(43,64)}
assert {p for p,_,_ in out}=={5,7,17,43}
assert (64+64+sum(next(v for q,_,v in out if q==p) for p in [5,7,17,43]))%128==0
for g in c.ell.group(32):
    D=sym(g,1024)-I
    chi=c.ell.determinant(g)
    for i,m in [(0,16),(2,64),(4,32)]:
        assert D[3,i]//2*m%128==0
        assert D[4,i]//2*m%128==(16*(chi-1) if i==4 else 0)%128
    if g[2]%4==0:
        assert not np.any(D[3]%8)
        assert D[3,0]//8%32==0
        assert D[3,4]//8%4==chi*(g[1]//2)%4
print('119 divided rows checked on marked group modulo 32')
