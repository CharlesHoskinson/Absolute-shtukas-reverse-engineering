from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'045'))
from eight import *
from itertools import product,combinations
def coord(x):
 g,k=x
 a,b,c,d=(i//8 for i in g)
 u,v,w,j,l,t=map(int,k)
 assert u%2==0 and (v-4*c)%8==(w-4*b)%8==0
 return np.array([a,b,c,d,u//2,(v-4*c)//8,(w-4*b)//8,j,l,t])%4
def invx(x):
 g,k=x
 return inv(g,256),(-pow(int(det(g,256)),-1,64)*k)%64
def power(x,m):
 y=one,np.zeros(6,dtype=int)
 for _ in range(m):y=prod(y,x)
 return y
S=lift((255,0,0,1))
T=prod(S,lift((1,2,0,1)))
Y=[S,T,*[generators(4)[j] for j in (0,2,3)]]
pairs=list(combinations(range(5),2))[1:]
def comm(x,y):return prod(conjugate(x,y),invx(y))
X=generators(8)
M=np.array([coord(conjugate(s,n))-coord(n) for s in Y for n in X])
rels=np.array([coord(power(x,2)) for x in Y]+[coord(comm(Y[i],Y[j])) for i,j in pairs]+[coord(power(prod(S,T),4))])
def binrank(rows):
 R={}
 for row in rows:
    v=sum(int(b)<<i for i,b in enumerate(row))
    while v:
        i=v.bit_length()-1
        if i not in R:R[i]=v;break
        v^=R[i]
 return len(R)
def digits(x):return ''.join(map(str,x))
def test():
 print('Y',[(x[0],x[1].tolist()) for x in Y])
 print('gamma',coord(gamma))
 U=np.array(list(product(range(4),repeat=5)))
 chars=[]
 for i in range(0,1024,32):
    V=np.hstack([np.repeat(U[i:i+32],1024,axis=0),np.tile(U,(32,1))])
    for row in M:
        if np.any(row%4):V=V[(V@row)%4==0]
    chars.extend(V)
 out={}
 for row in chars:
    v=rels@row%4
    assert not np.any(v[5:]%2)
    key=digits(np.r_[v[:5]%2,v[5:]//2])
    a=row@coord(gamma)%4
    if key in out:assert out[key][0]==a
    else:out[key]=a,digits(row)
 print('invariant',len(chars),'distinct',len(out),'rank',binrank(out),'gamma',sorted({a for a,b in out.values()}))
 basis=[]
 for k,(a,b) in out.items():
    if binrank(basis+[k])>len(basis):
        basis.append(k);print('basis',k,a,b)
 for p in (3,5,7,17,43):
    print('local',p,[red(mat(p,v,i),8) for v,i in [(1,0),(0,1),(1,1),(0,2)]])
 return out
if __name__=='__main__':test()
