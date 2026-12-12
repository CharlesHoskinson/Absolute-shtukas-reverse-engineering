from miller import *
from tower import K,rad,level,split,i,R,S,r,s,two,a,c,d
from check import load
b=i*(1+s-r)/(two*c)
F=[i,R,S,two,a,c,d]
def pt(x,y,u,v,w):
 h=u*v+u*w+v*w
 z=x+h
 l=(u+v+w)*h-y
 assert l*l==z*(z-1)*(z-r*r)
 return z,l
def coordinates():
 E.F=K;E.lam=r*r
 A=pt(r,-i*r*(r-1),a,b,-i*a*b)
 B=pt(1+s,s*(1+s),c,d,c*d)
 V=E.add(A,B)
 f=[1/f8(B,A),f8(A,B)/f8(V,B),f8(V,A)/f8(B,A),f8(A,B)]
 l=(1/a/f[2]).sqrt()
 w=(d/f[1]).sqrt()
 assert l is not None and w is not None
 return f+[two,l,w,K(3),K(5),K(7)]
def mod(x,z,p):
 ii,rr,ss,t,aa,bb,cc,dd=z
 vals=[ii,rr*215*pow(4,-1,p)%p,ss*215%p,t,aa,cc,dd]
 return x.eval(vals,lambda x:int(x.p)*pow(int(x.q),-1,p)%p)%p
def marked():
 q=coordinates()
 ds=json.loads((Path(__file__).resolve().parents[1]/'047/data.json').read_text())
 p,Z,_=ds[0]
 for j,expected in [(5,1255),(6,300)]:
    if mod(q[j],Z[0],p)!=expected:q[j]=-q[j]
    assert mod(q[j],Z[0],p)==expected
 return q
def alpha():
 y=K(1)
 for m,row in load().items():
    base=[K(1)]
    x=K(1)
    for j,v in enumerate((two,a,c,d)):
        if m>>j&1:x*=v
    for v in [i,R,S,x]:base+=[u*v for u in base]
    y*=sum(v*K(t.numerator)/t.denominator for v,t in zip(base,row))
 return y
if __name__=='__main__':
 q=marked()
 ds=json.loads((Path(__file__).resolve().parents[1]/'047/data.json').read_text())
 for line,(p,Z,_) in zip(Path(__file__).with_name('miller.txt').read_text().splitlines(),ds,strict=True):
    v=json.loads(line[line.index('['):line.index(']')+1])
    for j,x in enumerate(q):
        y=mod(x,Z[0],p)
        assert pow(y,(p-1)//4,p)==pow(Z[0][0],v[j],p)
        if j in (5,6):assert y==int(line.split()[j-7])
 print('verified marked radicands at',len(ds),'primes')
