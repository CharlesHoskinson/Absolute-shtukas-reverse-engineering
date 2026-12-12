"""Verify the seven compact factors against the pinned Round 47 table."""
from pathlib import Path
from fractions import Fraction
import json
here=Path(__file__).resolve().parent
def load():
 rows={}
 for line in (here/'certificate.gp').read_text().splitlines():
    m=int(line.split(',')[0][6:])
    assert m not in rows and line.endswith('])')
    rows[m]=list(map(Fraction,line.split('[')[1][:-2].split(',')))
    assert len(rows[m])==16
 assert list(rows)==[1,5,6,9,11,12,13]
 return rows
def leading5(p,z):
 assert p==14369
 i,r,s,t,a,b,c,d=z
 M=p**5
 def root(x,y):
    for _ in range(3):x=(x+y*pow(x,-1,M))*pow(2,-1,M)%M
    assert (x*x-y)%M==0
    return x
 i=root(i,-1);r=root(r,96*pow(215,-1,M));s=root(s,1-r*r)
 t=root(t,2);c=root(c,1+s)
 h=r*215*pow(4,-1,M)%M;k=215*s%M
 base=[1,i,h,h*i,k,k*i,h*k,h*k*i]
 q=sum(x.numerator*pow(x.denominator,-1,M)*y for x,y in zip(load()[5],base+[v*t*c for v in base]))%M
 assert q and q%p**4==0
 return q//p**4
def point(p,z,rows):
 i,r,s,t,a,b,c,d=z
 h=r*215*pow(4,-1,p)%p;k=215*s%p
 assert all(x%p==0 for x in [i*i+1,h*h-1290,k*k-25585,t*t-2,a*a-r,b*b-r+1,c*c-1-s,d*d-s])
 base=[1,i,h,h*i,k,k*i,h*k,h*k*i]
 alpha=1
 parts=[]
 roots={pow(i,e,p):e for e in range(4)}
 for m,row in rows.items():
    u=1
    for j,x in enumerate((t,a,c,d)):
        if m>>j&1:u=u*x%p
    value=sum(x*y for x,y in zip(row,base+[v*u for v in base]))%p
    if not value:
       assert m==5
       value=leading5(p,z)
    alpha=alpha*value%p
    parts.append(roots[pow(value,(p-1)//4,p)])
 log=roots[pow(alpha,(p-1)//4,p)]
 assert log==sum(parts)%4
 return log,parts
def verify():
 rows=load()
 totals=[0]*4;failures=[0]*7;tests=0
 data=json.loads((here.parent/'047/data.json').read_text())
 assert len(data)==32 and len(set(p for p,z,e in data))==32
 for p,Z,edges in data:
    assert len(Z)==128 and len(edges)==640
    coeff={m:[x.numerator*pow(x.denominator,-1,p)%p for x in row] for m,row in rows.items()}
    logs=[point(p,z,coeff) for z in Z]
    for a,_ in logs:totals[a]+=1
    for j,k,target in edges:
        a,u=logs[j];b,v=logs[k]
        assert (b-a)%4==target,(p,j,k,target,a,b)
        for l in range(7):failures[l]+=int((v[l]-u[l])%4!=0)
        tests+=1
 assert all(failures) and tests==20480 and totals[1]+totals[3]>0
 print('tests',tests,'values',totals,'omission mismatches',failures)
if __name__=='__main__':verify()
