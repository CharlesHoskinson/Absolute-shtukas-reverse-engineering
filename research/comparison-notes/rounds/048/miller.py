from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'047'))
from system47 import *
def f8(P,Q):
    u,v=Q;out=E.F(1)
    for j in range(3):
        x,y=P;out=out**2
        if y==0:
            assert j==2
            return out*(u-x)
        slope=(3*x*x-2*(1+E.lam)*x+E.lam)/(2*y)
        P=E.add(P,P)
        out*=((v-y)-slope*(u-x))/(u-P[0])
    return out
def roots(A,B):
    # ordered matrix characters, n=1+8X
    P,Q=E.mul(8,A),E.mul(8,B)
    def J(Y,T):return f8(Y,T)/f8(T,Y)
    V=E.add(P,Q)
    x,y,z,w=J(Q,A),J(V,A),J(P,B),J(V,B)
    return [1/x,z/w,y/x,z]
def run(p):
    P,Q=start(p)
    g,k,x=info(P,Q,p)
    A,B=E.half(P),E.half(Q)
    W=roots(A,B)
    z=E.pair(P,Q,32)**4
    a,b=E.mul(8,A),E.mul(8,B)
    V=E.add(a,b)
    assert [v**8 for v in W]==[1/f8(b,a),f8(a,b)/f8(V,b),f8(V,a)/f8(b,a),f8(a,b)]
    u=[E.log(z,v**(p-1),8) for v in W]
    assert u==[i//8 for i in g]
    i,r,s,t,a,b,c,d=obs(P,Q)
    Z=E.pair(P,Q,32)
    wl=Z**28*(a+b+i)/(t*E.f(E.add(P,P)))
    wm=E.f(E.add(Q,Q),1)*t/(c+d+1)
    rad=[j**8 for j in W]+[t,wl/W[2]**4,wm/W[1]**4,E.F(3),E.F(5),E.F(7)]
    assert all(j**p==j for j in rad)
    assert [E.log(i,j**((p-1)//4),4) for j in rad]==coord(g,k).tolist()
    print(p,coord(g,k).tolist(),scalar(rad[5]),scalar(rad[6]))
if __name__=='__main__':
 for p in list(primes())[:32]:run(p)
