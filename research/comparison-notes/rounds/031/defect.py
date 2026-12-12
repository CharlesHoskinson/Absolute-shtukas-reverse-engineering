import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'030'))
from check import *
def red(g,n=32):return tuple(int(a)%n for a in g)
def sec(g):return data(red(g))[0].copy()
def ell(g,k):
    l=lift(g,k)
    l[3]=(l[3]+32*k[3])%64+64*((k[1]//16)%2)
    return l
def vee(g,k):
    g0=red(g);s,w,a=data(g0)
    return (w+transw((k-s)%32,[1,1,1])+np.array([0,0,0,32*k[3]+64*(zbit(g0)+sum(int(t)//32 for t in red(g,64)[1:])),0]))%M
def bit(v):
    v=v%M
    assert v.tolist() in [[0]*5,[0,0,0,64,0]],v
    return int(v[3])//64
def conj(a,g):return mul(mul(a,g,64),inv(a,64),64)
def defect(a,g,k=None):
    if k is None:k=sec(g)
    b=conj(a,g);s=sec(a)
    t=(det(a,32)*k+(1-det(g,32))*s)%32
    return bit((I-sym(b,128))@ell(a,s)+sym(a,128)@vee(g,k)-vee(b,t))
flips=[(3,0,0,1),(1,0,2,1),(1,2,0,1)]
if __name__=='__main__':
    print(GENS)
    for a in flips:
        print(a,sec(a))
        print('trans',[defect(a,Id,k) for k in np.diag([2,8,8,1,1,1])])
        print('levels',[[defect(a,tuple(int(t) for t in np.array(Id)+k)) for k in np.eye(4,dtype=np.int64)*n] for n in [4,8,16,32]])
