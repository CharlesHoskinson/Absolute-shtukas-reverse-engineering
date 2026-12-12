from math import gcd
from mask import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'brox/ad742051/computations/CP-A43'))
from good_chars import alphabeta
B=verify_global()
S=np.array([1,8,8,8,1])
N=np.array([4,32,32,32,16])
M=N.copy();M[3]=128
A=np.eye(5,dtype=np.int64)
ker=[g for g in B if not np.any(((sym(g,128)-A)*S)%M[:,None])]
print('ker',len(ker))
def base(g):
    x=eps(g)
    expect=(int(det(g,4)==3)^int(x[0])^int(x[2]%2),int(x[0]))
    found=[]
    for i,j in it.product(range(2),repeat=2):
        v=(B[g][:,9]+i*AV[1,:,9]+j*AV[2,:,9])%32
        if alphabeta(g,2*v%32)==expect:found.append(v)
    assert len(found)==1
    return found[0]
for H in [8,4]:
    def project(v):
        u=v%N
        return (int(u[0]),int(u[1]),int(u[2]%8),int(u[3]%16),int(u[4]%H))
    print(H,len(set(project(base(g)) for g in ker)))
print('bases',sorted(set(tuple(map(int,base(g)%N)) for g in ker)))
for g in GENS:print(g,base(g))
assert len(ker)==32
assert {tuple(map(int,base(g)%N)) for g in ker}=={(0,a,b,a,c) for a,b,c in it.product([0,16],[0,16],[0,4])}
# Commutator on the step vectors. Corrections to m3 are invisible.
u=(1,0,2,1)
row=(sym(u,128)-A)[3]%128
print('row',row)
av=AV[:,:,9].copy()
av[4,3]+=16
def report(av,expect):
    ds=(av@row)%128
    assert not np.any(ds%32)
    print('step commutators',ds//32)
    assert (ds//32%2).tolist()==expect
report(av,[0,1,1,1,0,1])
C=np.array([[0,0,0,6,1,4,4],[0,1,1,1,0,0,1],[1,2,2,0,0,3,0],[0,1,0,0,0,0,0],[0,1,7,2,7,0,0]])
# Kummer parameters 2, lambda^-1, mu,3,5,7. Express 17,43 in this basis
# lambda^-1=5*43/(2^5*3), mu=7*17/(5*43).
R=np.array([[1,0,0,0,0,0],[0,0,0,1,0,0],[0,0,0,0,1,0],[0,0,0,0,0,1],[5,1,1,1,0,-1],[5,1,0,1,-1,0]])
vals=(C[:,1:]@R).T*np.array([1,4,2,4,1])*STEP[:,None]
report(4*vals-AV[:,:,9],[0,1,1,0,0,0])
z=4*vals-AV[:,:,9]
print('new translations',z%N)
for g in GENS:
    w=(sym(g,128,False)-A)[3]
    print(g,((z@w)%128)//32)
for vec in [av,z]:
 for g in [(1,0,2,1),(1,2,0,1)]:
    w=(sym(g,128,False)-A)[3]
    print('cross',g,((vec@w)%128)//32)
for p in (3,5,7,17,43):
    for x in PARAMS[1:3]:
        v,u=vp(x,p);w,y=vp(21,p)
        h=modfrac((-1)**(v*w%2)*u**w*y**(-v),p)
        r=pow(h,(p-1)//gcd(4,p-1),p)
        print('tame',p,x,h,r)
for a,b,c,d in it.product(range(1,8,2),range(0,8,2),range(0,8,2),range(1,8,4)):
    g=a,b,c,d
    e=(sym(g,128,False)-A)[:,4]*12
    assert not np.any(e%32)
    assert e[3]//32%4==3*eps(g)[2]%4
assert np.all((z[3:]-np.array([[0,0,0,0,12],[0]*5,[0,0,0,0,12]]))%N==0)
print('128 untwisted columns verified and 3 radical directions removed in Q prime')
