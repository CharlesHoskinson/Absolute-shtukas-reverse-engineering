from pathlib import Path
from fractions import Fraction as F
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'brox/f3bcdeb3/computations/CP-IR55'))
from check_qwitt import phi, direct_matrix, residue_maps, echelon

def restricted(p,e,u,j,m):
    fr,rho=residue_maps(p,e,u)
    rows=[[int(a==b) for b in range(e)] for a in range(e-m,e)]
    rank=0
    for i in range(j+1):
        active=[fr(x) for x in rows if any(fr(x))]
        rank+=phi(p,j-i)*len(active)
        rows=echelon(p,active+[rho(x) for x in rows if not any(fr(x))])
    return rank

def direct(p,e,u,j):
    # Add columns in descending uniformizer exponent, all q powers.
    cols=list(direct_matrix(p,e,u,j,1))
    assert len(cols)==e*p**j
    pivots={}
    yield 0
    for b in reversed(range(e)):
        for col in cols[b::e]:
            v=col.copy()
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

n=eq=0
for p,J in [(2,5),(3,3),(5,2),(7,1)]:
 for e in range(2,17):
  for u in (0,1):
   for j in range(J+1):
    for m,r in enumerate(direct(p,e,u,j)):
     assert r==restricted(p,e,u,j,m),(p,e,u,j,m,r)
     t=m-F(m*p**j-r,phi(p,j+1))
     assert t>=m*F(p-2,p-1)
     if p==2:
      assert (t==0)==(2**(j+1)*m<=e)
      if 2**(j+1)*m==e:eq+=1
      b=e//2**(j+1)
      assert t>=F(max(0,m*(m+1)-b*(b+1)),4*e)
     n+=1
assert restricted(2,8,0,2,1)==0<restricted(2,8,0,3,1)
assert restricted(2,8,0,3,1)<8
assert restricted(2,8,0,3,1)==1
print(n,'direct graph ranks including',eq,'dyadic equality cases')
print('e=8 length=1 at k=3 and 4: zero then 1/8. Full survival fails.')
