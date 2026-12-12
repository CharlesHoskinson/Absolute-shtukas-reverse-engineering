from probe import *
Cz=np.array([[0,0,0,7,1,0,7],[0,0,0,0,0,0,0],[1,2,2,0,0,1,0],[0,1,0,0,0,0,0],[0,6,5,5,0,0,1]])
R=np.array([[1,0,0,0,0,0],[0,0,0,1,0,0],[0,0,0,0,1,0],[0,0,0,0,0,1],[5,1,1,1,0,-1],[5,1,0,1,-1,0]])
D=(AV[:,:,9].T+4*np.array(weights)[:,None]*(Cz[:,1:]@R)*STEP)%32
D[:,1:3]=2*D[:,1:3]%32
sys.path.insert(0,str(base/'brox/ad742051/computations/CP-A43'))
from good_chars import alphabeta
sys.path.insert(0,str(base/'brox/37858588/computations/CP-IR02'))
from check_quadratic import quadratic_phases
def section(B,g):
 k=eps(g)
 for a,b in it.product(range(2),repeat=2):
    l=k+np.array([0,4*a,4*b,0,0,0])
    y=(B[g][:,9]+trans(l-k)[:,9])%32
    if alphabeta(g,2*y%32)==(int(det(g,4)==3)^int(k[0])^int(k[2]%2),int(k[0])):
        yield (y+4*np.array(weights)*(Cz@np.r_[(det(g,64)-1)//2,R@l]))%[8,32,16,32,8],l[:3]
low=np.array([8,32,16,32,8])
high=np.array([8,64,16,64,8])
jump=np.array([0,32,0,32,0])
steps=np.array([2,8,8])
def build(B):
 phases=quadratic_phases()
 assert not np.any(D%low[:,None])
 V={}
 for g in B:
    V[g],=section(B,g)
    assert tuple(V[g][1][1:])==phases[tuple(x%16 for x in g)][:2]
    assert not np.any(V[g][0][[1,3]]%2)
 iden=(1,0,0,1)
 J={iden:np.zeros(5,dtype=np.int64)}
 queue=[iden]
 generators=[V[h][0]+int(i==1)*jump for i,h in enumerate(GENS)]
 checked=0
 for g in queue:
    m=sym(g,64)
    assert not np.any((m*high)%high[:,None])
    assert not np.any((m@jump-jump)%high)
    assert np.array_equal(J[g]%low,V[g][0])
    for h,val in zip(GENS,generators):
        t=mul(g,h,32)
        carry=V[g][1]+det(g,64)*V[h][1]-V[t][1]
        assert not np.any(carry%steps)
        v=(J[g]+m@val-jump*sum(carry//steps))%high
        if t not in J:J[t]=v;queue.append(t)
        assert np.array_equal(J[t],v)
        checked+=1
 assert len(J)==len(B)==32768 and checked==163840
 assert all(np.array_equal(J[h],v) for h,v in zip(GENS,generators))
 print('Z signed sections',len(J),'checked right edges',checked)
 return J,V
