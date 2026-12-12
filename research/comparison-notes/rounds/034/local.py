import sys
from pathlib import Path
base=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(base/'rounds/033'),str(base/'brox/417f46b5/computations/CP-IR03')]
from full import *
import check_artin as c
from tame import tame_log
def matrix(p,s,N):
    I=eye(5)
    if not p:
        gs=[(N-1,0,0,1)]
        return gs,[[(a+b)%N for a,b in zip(x,y)] for x,y in zip(I,dual(gs[0],N))]
    gs=[marked(g,ODD_PLACES[p][0],s,N) for g in ((p,0,0,1),GEN[-1])]
    F,J=[dual(g,N) for g in gs]
    P=I
    S=[[0]*5 for _ in range(5)]
    for _ in range(p):
        S=[[(a+b)%N for a,b in zip(x,y)] for x,y in zip(S,P)]
        P=matmul(P,J,N)
    return gs,[[(a-b)%N for a,b in zip(i+list(f),x+y)] for i,f,x,y in zip(I,F,P,S)]
@cache
def system(p,s,N=1<<20):
    gs,A=matrix(p,s,N)
    L,ds,R=diagonalize(A,N)
    B=matmul(L,A,N)
    assert all(d<N//32 for d in ds if d<N)
    rows=[[a//d%32 for a in row] for row,d in zip(B,ds) if d<N]
    return gs,ds,rows
def columns(p,o=1):
    out=[]
    for j in [1,3,2]:
        for a in U:
            k=[int(a<0)] if not p else tame_log(Fraction(a),p)
            out.append([int(i==j)*q*o*(16 if j==2 else 8) for q in k for i in range(5)])
    return out
def coeffs(p,s):
    gs,ds,B=system(p,s)
    C=columns(p)
    print('prime',p,'scale',s,'pivots',ds)
    for r in B:
        row=[dot(r,v)%32//8 for v in C]
        print(' ',''.join(map(str,r[0:0])),r,''.join(map(str,row)))
if __name__=='__main__':
 for p in PLACES:
    for s in ([1,3] if p else [1]):coeffs(p,s)
