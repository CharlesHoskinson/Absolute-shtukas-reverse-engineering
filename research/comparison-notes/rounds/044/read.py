from pathlib import Path
import sys
base=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(base/'rounds/043'),str(base/'rounds/032')]
from zlift import *
from lift import offs
from rational import rec,dyad
from primitive import Place,mu,Q
I=np.eye(5,dtype=np.int64)
B=verify_global()
J,V=build(B)
def lowg(g):return tuple(x%32 for x in g)
def beta(g,k):
 return (B[lowg(g)][:,9]+trans(k-eps(g))[:,9])%32
def z(g,k):
 return (beta(g,k)+4*np.array(weights)*(Cz@np.r_[(det(g,64)-1)//2,R@k]))%32
def L3(g,k):
 d=k[:3]-V[lowg(g)][1]
 assert not np.any(d%steps)
 val=int(J[lowg(g)][3]+32*sum(d//steps))%64
 assert val%32==z(g,k)[3]
 return val
def L4(g,k):
 a,b,c,d=g
 assert c%4==0
 nu=k[1]//2+6*k[0]+4*k[4]+(det(g,64)-1)//2
 val=(2*nu+16*k[0]+4*(Cz[4,1:]@(R@k))+32*(c//4)*((d-1)//4))%64
 assert val%32==z(g,k)[4],(g,k,val,z(g,k))
 return int(val)
def mat(p,v,i):
 W=PLACES[p][1]
 h=pow(p,v,512)
 g=mul(mul(inv(W,512),(h,2*i*h%512,0,1),512),W,512)
 return tuple((-a if g[3]%4==3 else a)%512 for a in g)
def data(p):
 if p in [2,0]:
    for G,K,fr,r,o in variants(p,(-1,1)):
        if fr:continue
        if not all(not np.any((k[:3]-V[lowg(g)][1])%steps) for g,k in zip(G,K)):continue
        if not p:
            G=[(-1,0,0,1)]
            K=np.array([[0,-14,0,0,0,0]])
        else:
            G=[(1,0,2*(a+85*b),chi) for chi,a,b in dyad]
            G=[tuple((-x if g[3]%4==3 else x)%512 for x in g) for g in G]
        return G,K,r
 r=1 if p in (7,17) else 31
 G=[mat(p,1,0),mat(p,0,1)]
 ks=local_data(p)[2]
 K=(r*ks*np.array([1,-1,1,1,1,1])+np.array([p-1,0])[:,None]*np.array([*offs[p],0,0,0]))%64
 return G,K,r
def solve(p):
 G,K,r=data(p)
 M=np.vstack([sym(g,512)-I for g in G])
 rhs=2*np.concatenate([z(g,k) for g,k in zip(G,K)])
 if p==2:rhs[4::5]-=8*r*np.array([0,1,2,0])
 w=solve_many(M,rhs[:,None],64)[:,0]
 assert not np.any((rhs-M@w)%64)
 q3=np.array([(L3(g,k)-((sym(g,512)-I)[3]@w)//2)%64 for g,k in zip(G,K)])
 assert not np.any(q3%32)
 print('local',p,'v',w.tolist(),'q3',list(map(int,q3//32)))
 return G,K,M,w,q3//32
A=(1,0,2,1)
ka=np.array([0,1,0,0,0,0])
def chi7(g,k):return k[5]%2
def L(g,k):return (L3(g,k)+32*chi7(g,k))%64
words=[]
def calc(p):
 G,K,M,w,q3=solve(p)
 adj=(q3+[chi7(g,k) for g,k in zip(G,K)])%2
 if p in (0,7):assert not adj[-1]
 q=int(np.array(rec(p,Q(30)))@adj)%2
 # Test the proposed projection in the hint using the original A210 representative.
 rhs=2*np.concatenate([beta(g,k) for g,k in zip(G,K)])
 va=solve_many(M,rhs[:,None],32)[:,0]
 tmp=(rhs-M@va)%64
 assert not np.any(tmp%32)
 hint=np.array([int(np.array(rec(p,Q(d)))@(tmp[4::5]//32))%2 for d in (mu,10,6)])
 print('rational',p,q,'hint',hint.tolist())
 for d0 in (mu,10):
    # A nonunique A210 primitive might change one of the proposed test bits.
    row=np.array(rec(p,Q(d0)))@M[4::5]
    U=np.vstack([2*M,row])
    b=np.zeros(len(U),dtype=np.int64);b[-1]=32
    sol=solve_many(U,b[:,None],64)
    if sol is not None:
        assert not np.any((U@sol[:,0]-b)%64)
        print('hint variation',p,str(d0),sol[:,0].tolist())
 tval=4*q
 if p in (0,2,3):return tval,hint
 t=Place(p)
 for j in range(2//t.e):
    _,(v,i),off=t.basis(j)
    h=mat(p,v,i)
    g=mul(mul(inv(A,512),h,512),A,512) if j else h
    # k(F^v I^i) by the Kummer law
    d=pow(p,v,512)
    a=(pow(p,v,64*(p-1))-1)//(p-1)
    k=(a*K[0]+d*i*K[1]+j*(d-1)*ka)%64
    assert not np.any((k[:3]-V[lowg(g)][1])%steps)
    vw=(sym(inv(A,512),512)@(w+2*z(A,ka)))%512 if j else w
    mv=(sym(g,512)-I)@vw
    assert not np.any((2*z(g,k)-mv)%64)
    q4=(L4(g,k)-mv[4]//2)%64
    q0=(L(g,k)-mv[3]//2)%256
    assert q4%32==q0%32==0
    words.append((g,k))
    print('word',p,j,(v,i),'g',g,'k',k.tolist(),'base',q0//32,'fourth',q4//32)
    tval+=q0//32+4*(q4//32)
 return tval,hint
if __name__=='__main__':
 vals=[calc(p) for p in (0,2,3,5,7,17,43)]
 print('constant mod 8',sum(t for t,h in vals)%8,'hint mu 10 6',sum(h for t,h in vals)%2)
 assert sum(t for t,h in vals)%8==2
 assert list(sum(h for t,h in vals)%2)==[0,1,0]
