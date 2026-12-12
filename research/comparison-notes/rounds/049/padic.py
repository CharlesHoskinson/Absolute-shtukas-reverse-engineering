from factors import *
from fractions import Fraction as Q
def init(t,n):
 global p,m,N,tau,unit,T
 T=t;p=t.p;m=p**n;N=t.n;tau=Q(h.PLACES[p][0])
 unit=res(tau/p)
def res(x):return int(x.numerator)*pow(int(x.denominator),-1,m)%m
def val(x):
 assert x
 j=0
 while x%p==0:j+=1;x//=p
 return j
class Ring:
 def __init__(self,x,j=0):
    self.j=j;self.x=x
 def shift(self,j):return Ring(self.x,self.j+j)
 def align(self,j):
    d,r=divmod(self.j-j,4);assert d>=0
    return [(a*pow(p*unit,d+(k<r),m)%m,b*pow(p*unit,d+(k<r),m)%m) for k in range(4) for a,b in [self.x[k-r]]]
 def __add__(self,y):
    j=min(self.j,y.j)
    return Ring([((a+c)%m,(b+d)%m) for (a,b),(c,d) in zip(self.align(j),y.align(j))],j)
 def __neg__(self):return Ring([(-a,-b) for a,b in self.x],self.j)
 def __sub__(self,y):return self+-y
 def __mul__(self,y):
    z=[(0,0)]*4
    for j,(a,b) in enumerate(self.x):
        for l,(c,d) in enumerate(y.x):
            k=(j+l)%4;u,v=z[k];f=p*unit if j+l>=4 else 1
            z[k]=((u+f*(a*c+N*b*d))%m,(v+f*(a*d+b*c))%m)
    return Ring(z,self.j+y.j)
 def lead(self):
    d=min(4*val(x)+k for k,z in enumerate(self.x) for x in z if x)
    a,b=self.x[d%4];u=pow(unit,-(d//4),p)
    return Q(self.j+d,4),Q(T.logs[(a//p**(d//4)*u%p,b//p**(d//4)*u%p)])
def scalar(x):
 x=Q(x)
 if not x:return Ring([(0,0)]*4)
 v=val(x.numerator)-val(x.denominator)
 return Ring([(res(x/tau**v),0)]+[(0,0)]*3,4*v)
def sqrt(x,lead):
 v,j=lead;assert (4*v)%1==j%1==0
 u=x.shift(-int(8*v))
 assert u.j==0,(lead,u.j)
 y=Ring([T.pow(T.H,-int(j))]+[(0,0)]*3)
 for _ in range(9):y=y*(scalar(3)-u*y*y)*scalar(Q(1,2))
 z=(u*y).shift(int(4*v))
 assert T.eq(z.lead(),lead) and all(not a and not b for a,b in (z*z-x).x)
 return z
def embedding(t,second,n):
 init(t,n)
 f=t.e==1
 i=sqrt(scalar(-1),t.unit(t.ig))
 two=sqrt(scalar(2),t.sqrt2)
 r=sqrt(scalar(Q(96,215)),t.mono(1 if second else -1) if f else (Q(-1,2),t.mono(Q(-1,4))[1]))
 s=sqrt(scalar(Q(119,215)),(Q(1,2),t.mono(4)[1]) if f else (Q(-1,2),t.it+t.mono(Q(1,4))[1]))
 a=sqrt(r,t.unit(0 if second else t.ig) if f else (Q(-1,4),t.ig-t.mono(2)[1]))
 c=sqrt(scalar(1)+s,t.unit(0) if f else (Q(-1,4),t.zt-t.mono(2)[1]))
 d=sqrt(s,(Q(1,4),t.mono(2)[1]) if f else (Q(-1,4),t.zt-t.mono(2)[1]))
 return [i,r*scalar(Q(215,4)),s*scalar(215),two,a,c,d]
def evaluate(x,z):
 return x.eval(z,lambda q:scalar(Q(int(q.p),int(q.q)))).lead()
