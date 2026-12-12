from pathlib import Path
from fractions import Fraction as Q
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'brox/f3bcdeb3/computations/CP-IR55'))
from check_qwitt import direct_matrix,phi

def ranks(p,e,c,k):
    j=k-1
    cols=list(direct_matrix(p,e,c,j,1))
    pivots={}
    yield 0
    for b in reversed(range(e)):
        for v in cols[b::e]:
            while v:
                i=min(v)
                if i not in pivots:
                    t=pow(v[i],-1,p)
                    pivots[i]={a:t*z%p for a,z in v.items()}
                    break
                c=v[i]
                for a,z in pivots[i].items():
                    v[a]=(v.get(a,0)-c*z)%p
                    if not v[a]:del v[a]
        yield len(pivots)

def measured(p,e,k,m,r):
    return Q(m,e)*Q(p-2,p-1)+Q(r,e*phi(p,k))

def floor_trace(p,k,x):
    z=x-min(x,1)*Q(1,p-1)
    s=Q(1)
    for d in range(1,k+1):
        a=Q(1,p**d)
        s-=a
        z+=min(a,max(0,x-s))*(a if d<k else Q(1,phi(p,k)))
    return z

if __name__=='__main__':
 n=bases=drop=0
 for p,K in [(2,4),(3,3),(5,2),(7,2)]:
  for k in range(1,K+1):
   for e in range(2,10):
    for c in (0,1):
     base=list(ranks(p,e,c,k))
     for r in sorted({2,3,p**k}):
      if r*e*p**(k-1)>720:continue
      up=list(ranks(p,r*e,[1]+[0]*(r-1)+[c],k))
      for m,a in enumerate(base):
       z=measured(p,e,k,m,a)
       y=measured(p,r*e,k,r*m,up[r*m])
       x=Q(m,e)
       w=floor_trace(p,k,x)
       assert w<=y<=z<=x,(p,k,e,c,r,m,w,y,z)
       if y<z:drop+=1
       if r==p**k:
        assert w==y
        bases+=1
       n+=1
 print(n,'direct extension comparisons,',drop,'strict decreases,',bases,'root-tower equalities')
 for p in (2,3,5,7,11):
  for k in range(1,10):
   assert 1-floor_trace(p,k,Q(1))==Q(p,p*p-1)*(1-Q(1,p**(2*k)))
   values=[floor_trace(p,k,Q(i,256)) for i in range(513)]
   assert all(a<=b<=a+Q(1,256) for a,b in zip(values,values[1:]))
   assert all(a+c>=2*b for a,b,c in zip(values,values[1:],values[2:]))
   if p==2:
    assert all(3*y+Q(1,4**k)>=Q(i,256)**2 for i,y in enumerate(values[:257]))
 print('45 convexity, slope and sharp maximum loss grids')
 assert floor_trace(2,1,Q(1,2))==0
 assert floor_trace(2,2,Q(1,2))==Q(1,8)
 assert floor_trace(3,1,Q(1,2))==Q(1,4)
