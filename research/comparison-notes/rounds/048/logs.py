from pathlib import Path
import sys,os,json
from fractions import Fraction
here48=Path(__file__).resolve().parent
sys.path.insert(0,str(here48.parent/'047'))
from search47 import *
tmp=Path(os.environ['TMPDIR'])/'shtuka48'
def loadfield(m,folder):
 lines=(folder/f'{m}.out').read_text().splitlines()
 assert lines[-1].startswith('done ')
 cols=[[Fraction(t) for t in row.split('[',1)[1][:-1].split(', ')] for row in lines if row.startswith('base ')]
 units=[json.loads(row.split(' ',3)[3]) for row in lines if row.startswith('col ')]
 U=np.zeros((len(units),len(cols)),dtype=np.int64)
 for j,col in enumerate(units):
    for k,e in col:U[j,k-1]+=e
 return cols,U
def basis(m,Z,p):
 i,r,s,t,a,b,c,d=np.array(Z,dtype=np.int64).T
 B=[np.ones_like(i)]
 x=B[0]
 for j,q in enumerate((t,a,c,d)):
    if m>>j&1:x=x*q%p
 for q in [i,r*215*pow(4,-1,p)%p,s*215%p,x]:
    B+=[q*y%p for y in B]
 return np.array(B)
def lead(col,p,z,m):
 i,r,s,t,a,b,c,d=map(int,z)
 for n in (2,4,8,16,32):
    P=p**n
    def lift(x,q):
        for _ in range(n.bit_length()):x=(x+q*pow(x,-1,P))*pow(2,-1,P)%P
        assert (x*x-q)%P==0
        return x
    i=lift(i,-1);r=lift(r,96*pow(215,-1,P));s=lift(s,1-r*r)
    t=lift(t,2);a=lift(a,r);c=lift(c,1+s);d=lift(d,s)
    x=1
    for j,v in enumerate((t,a,c,d)):
        if m>>j&1:x=x*v%P
    B=[1]
    for q in (i,r*215*pow(4,-1,P),s*215,x):B+=[q*y%P for y in B]
    u=sum(t.numerator*pow(t.denominator,-1,P)*v for t,v in zip(col,B))%P
    if u:
        e=0
        while u%p==0:u//=p;e+=1
        return u%p,e
 raise ValueError(p,m)
def logs(m,cols,U,p,Z):
 V=np.array([[x.numerator*pow(x.denominator,-1,p)%p for x in row] for row in cols])@basis(m,Z,p)%p
 vals=np.zeros_like(V)
 for a,j in zip(*np.where(V==0)):
    V[a,j],vals[a,j]=lead(cols[a],p,Z[j],m)
 if np.any(vals):assert not np.any(U@vals%256)
 i,r,s,t,*_=np.array(Z,dtype=np.int64).T
 z=(1+i)*t*pow(2,-1,p)%p
 n=min((p-1)&(1-p),64)
 for _ in range(n.bit_length()-4):
    z=np.array([int(sqrt_mod(int(x),p)) for x in z])
 assert all(pow(int(x),n//8,p)==int(y) for x,y in zip(z,(1+i)*t*pow(2,-1,p)%p))
 h=np.ones_like(V)
 for j in bin((p-1)//n)[2:]:
    h=h*h%p
    if j=='1':h=h*V%p
 L=np.full_like(V,-1)
 for j in range(V.shape[1]):
    D={pow(int(z[j]),k,p):k for k in range(n)}
    L[:,j]=[D[x] for x in h[:,j]]
 return U@L%n
def calc(m,folder):
 C,U=loadfield(m,folder)
 T=np.hstack([logs(m,C,U,p,Z) for p,Z,_ in data()])
 print(m,len(C),len(U),'rank',len(U)-len(binary(T)[1]),flush=True)
 np.save(tmp/f'{m}.npy',T.astype(np.uint8))
if __name__=='__main__':
 for m in map(int,sys.argv[1:]):calc(m,tmp/'fields')
