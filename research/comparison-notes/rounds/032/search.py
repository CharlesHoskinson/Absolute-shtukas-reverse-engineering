from itertools import combinations
from math import gcd
from fractions import Fraction as F
U=[-1,2,3,5,7,17,43]
def factors(n):
 v=[int(n<0)]
 n=abs(n)
 for p in U[1:]:
    i=0
    while n%p==0:i+=1;n//=p
    v.append(i%4)
 assert n==1
 return v
def sub(x,y):return [(a-b)%4 for a,b in zip(x,y)]
def vec(x):return sub(factors(x.numerator),factors(x.denominator))
def wedge(a,b):
 v=[(a[i]*b[j]-a[j]*b[i])%4 for i,j in combinations(range(7),2)]
 for j in range(1,7):v[j-1]=(v[j-1]+a[j]*b[j])%2
 return v+[a[0]*b[0]%2]
def smooth(b):
 s={1}
 for p in U[1:]:
    for x in list(s):
        while x*p<=b:x*=p;s.add(x)
 return s
def solve(cols,target):
 n=len(cols)
 rows=[list(r) for r in zip(*cols,target)]
 from itertools import chain
 piv=[]
 for scale in (1,2):
    for i in range(n):
        if i in piv:continue
        k=len(piv)
        r=next((r for r in range(k,len(rows)) if gcd(rows[r][i],4)==scale),None)
        if r is None:continue
        rows[k],rows[r]=rows[r],rows[k]
        if rows[k][i]==3:rows[k]=[(-x)%4 for x in rows[k]]
        for j in range(k+1,len(rows)):
            if rows[j][i]:
                q=rows[j][i]//scale
                rows[j]=[(a-q*b)%4 for a,b in zip(rows[j],rows[k])]
        piv.append(i)
 x=[0]*n
 if any(r[-1] for r in rows[len(piv):]):return None
 for i,r in reversed(list(zip(piv,rows))):
    a=(r[-1]-sum(u*v for u,v in zip(x,r)))%4
    if a%r[i]:return None
    x[i]=a//r[i]
 assert all((a-sum(u*v for u,v in zip(x,r)))%4==0 for a,r in zip(target,zip(*cols)))
 return x
if __name__=='__main__':
 s=smooth(1000000);pairs=[]
 for b in sorted(s):
    for a in sorted(x for x in s if x*2<=b):
        if gcd(a,b)==1 and b-a in s:pairs.append(F(a,b))
 print(len(pairs))
 fix=[[2*int(i==j) for j in range(22)] for i in [*range(6),21]]
 target=wedge(vec(F(119,215)),vec(F(540)))
 def attempt(ps):return solve(fix+[wedge(vec(t),vec(1-t)) for t in ps],target)
 x=attempt(pairs)
 if x:
    ps=[a for a,b in zip(pairs,x[len(fix):]) if b]
    for a in list(ps):
        if attempt([b for b in ps if b!=a]):ps.remove(a)
    print(list(zip(map(str,ps),attempt(ps)[len(fix):])))
 else: print('no solution')
