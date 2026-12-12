from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'032'))
from primitive import *
def quad(a,b):return Q(a),Q(b)
def sq(x):
 a,b=x
 return a*a+1290*b*b,2*a*b
def norm(x,y,d):
 return tuple(a-d*b for a,b in zip(sq(x),sq(y)))
assert norm(quad(106,3),quad(65,2),-2)==(34**2*36,34**2)
R=Q(4,215)
assert norm(quad(-24,22*R),quad(-12,23*R),2)==(4*Q(1704,215),48*R)
def evaluate(p,j,flip):
 t=Place(p)
 roots,(v,k),_=t.basis(j)
 m=t.mono;M=t.prodall;P=t.powm;D=t.quot
 act=lambda x:t.act(x,v,k)
 bit=lambda x:t.sign(act(x),x)
 def plus(x,y,n):
    a=t.addm(x,y)
    if a is None:a=D(n,t.addm(x,t.neg(y)))
    return a
 def lin(a,b):
    return plus(m(a),M(m(b),h),m(a*a-1290*b*b))
 def J(c,x,y,b):
    # c is sqrt of first radicand, b is sqrt of norm
    a=plus(x,M(y,c),P(b,2))
    root=t.root(a)
    return t.sign(act(root),D(act(b),root) if bit(c) else root)
 i=t.unity(4);d=t.sqrt2
 s=P(M(roots[5],P(roots[7],2),roots[4],P(roots[1],-5),P(roots[2],-1)),4)
 assert t.eq(P(s,2),m(mu))
 r=t.neg(P(roots[7],8));h=M(m(Q(215,4)),r)
 assert t.eq(P(h,2),m(1290))
 zroot=P(roots[8],4);rroot=M(i,P(roots[7],4))
 assert t.eq(P(rroot,2),r)
 w=lin(36,1)
 wr=t.root(w)
 if flip:wr=t.neg(wr)
 w4=t.root(wr)
 wlog=(act(w4)[1]-w4[1])*4*t.ori/t.N
 assert wlog.denominator==1
 a15=M(P(roots[2],4),P(roots[3],4))
 vals=[J(zroot,m(1),m(1),rroot),
       J(M(m(215),s),m(160),m(1),a15),
       J(M(i,h,s),m(Q(6,5)),m(Q(1,5)),M(d,a15)),
       J(i,m(1),m(1),d),
       J(d,D(lin(-24,22*R),m(2)),D(lin(-12,23*R),m(2)),M(wr,rroot,zroot)),
       J(M(i,d),D(lin(106,3),m(34)),D(lin(65,2),m(34)),wr)]
 B,E,A,C=map(bit,[i,s,zroot,P(roots[7],4)])
 L=bit(d)
 assert A==C==0
 return (B,E,A,C,L),vals,int(wlog)%4
if __name__=='__main__':
 totals=[0]*3
 parity=[0]*5
 for p in [5,7,17,43]:
    for j in range(1 if p in (5,43) else 2):
        x,v,q=evaluate(p,j,False)
        y,u,l=evaluate(p,j,True)
        assert x==y and (2*sum(v[4:])+q-2*sum(u[4:])-l)%4==0
        print(p,j,x,v,q)
        adj=[2*parity[2]*(x[0]+x[3]),2*parity[1]*x[4],2*parity[4]*(x[0]+x[3]+x[2])]
        for a,b in enumerate([2*v[0],2*sum(v[1:4]),2*sum(v[4:])+q]):
            totals[a]=(totals[a]+b+adj[a])%4
        parity=[(a+b)%2 for a,b in zip(parity,x)]
 assert not any(parity)
 # kappa4(15) on gamma
 totals[1]=(totals[1]+56+58)%4
 print('gamma',totals)
