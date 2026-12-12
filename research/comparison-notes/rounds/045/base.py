import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'044'))
from read import *
from functools import lru_cache
one=(1,0,0,1)
def gens(n):return [tuple(int(i==j)*n+a for i,a in enumerate(one)) for j in range(4)]
def sec(g):return np.r_[V[lowg(g)][1],0,0,0]
def prod(x,y):
 g,k=x;h,l=y
 return mul(g,h,256),(k+det(g,256)*l)%64
def vec(g,k):
 v=z(g,k);v[3]=L(g,k)
 return v
def trans3(t):
 assert not np.any(t[:3]%steps)
 return 32*(sum(t[:3]//steps)+t[5])
def red(g,n=32):return tuple(int(x%n) for x in g)
def show():
 for j in [4,8,16,32]:
    for g in gens(j):
        k=sec(g);x=vec(g,k)
        print(g,k[:3].tolist(),x.tolist(),sym(g,256)[3].tolist())
 g=(41,48,144,25);k=np.array([46,24,40,56,58,18])
 print('gamma',sec(g).tolist(),vec(g,k).tolist(),trans3(k-sec(g)))
if __name__=='__main__':show()
