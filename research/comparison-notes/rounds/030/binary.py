from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'029'))
from mask import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'brox/ad742051/computations/CP-A43'))
from good_chars import alphabeta
from collections import Counter
C=np.array([[0,0,0,6,1,4,4],[0,1,1,1,0,0,1],[1,2,2,0,0,3,0],[0,1,0,0,0,0,0],[0,1,7,2,7,0,0]])
R=np.array([[1,0,0,0,0,0],[0,0,0,1,0,0],[0,0,0,0,1,0],[0,0,0,0,0,1],[5,1,1,1,0,-1],[5,1,0,1,-1,0]])
B=verify_global()
I=np.eye(5,dtype=np.int64)
def beta(g,k):return (B[tuple(a%32 for a in g)]+trans(k-eps(g)))[:,9]%32
def zval(g,k):
    rad=np.r_[(det(g,64)-1)//2,R@k]
    return (4*np.array([1,4,2,4,1])*(C@rad)-beta(g,k))%32
def pv(g,k):
    v=zval(g,k);v[4]-=12*(k[3]+k[5])
    return v%[4,32,32,32,16]
def norm(x):
    a,b,c,d,e=map(int,x)
    return np.array([a%4,b%32,c%16,(d-32*(c//16))%64,e%8])
def section(g):
    for a,b in it.product(range(2),repeat=2):
        k=eps(g)+np.array([0,4*a,4*b,0,0,0])
        if alphabeta(g,2*beta(g,k)%32)==(int(det(g,4)==3)^int(k[0])^int(k[2]%2),int(k[0])): yield k
rows=np.array([[0,0,8,0,0],[24,8,0,0,0],[28,0,16,40,4],[11,0,24,0,0],[28,16,24,0,31]])
def make():
    e=(1,0,0,1);q=[e];J={e:np.zeros(5,dtype=np.int64)}
    acts=[sym(g,128) for g in GENS]
    for g,r in zip(GENS,rows):
        k,=section(g)
        assert np.array_equal(norm(r)%32,norm(pv(g,k))%32)
    for h in q:
        for i,g in enumerate(GENS):
            j=mul(g,h,32);x=norm(rows[i]+acts[i]@J[h])
            if j not in J:q.append(j);J[j]=x
            else:assert np.array_equal(x,J[j])
    assert len(J)==32768
    print('J vertices/edges',len(J),len(J)*5)
    return J
J=make()
def lift(g,k):
    t=pv(g,k)
    j=J[tuple(x%32 for x in g)]
    t[3]=(j[3]+32*(t[2]//16))%64
    assert t[3]%32==pv(g,k)[3] and np.array_equal(norm(t),j)
    return t
def allowed(p,G,K):
    want=[(1,0)] if not p else [tuple(y%2 for y in x) for x in zip(*(kodd(a,p,PLACES[p][0]) for a in (-51170,42)))]
    return want==[alphabeta(g,2*beta(g,k)%32) for g,k in zip(G,K)]
def relation(p,G,K):
    rows=[lift(g,k) for g,k in zip(G,K)]
    acts=[sym(g,128) for g in G]
    if not p:err=(I+acts[0])@rows[0]
    else:
        f,t=acts;x,y=rows
        u=I.copy();s=0*I
        for _ in range(p):s=(s+u)%128;u=u@t%128
        err=(I-u)@x+(f-s)@y
    assert not np.any(err%[4,32,32,64,16])
    return int(err[3]//64%2)
if __name__=='__main__':
 for p in (0,3,7,43):
    hits=Counter()
    for G,K,frame,r,o in variants(p,(-1,1)):
        if allowed(p,G,K):hits[frame,r%8,o[:3],relation(p,G,K)]+=1
    print(p,hits)
