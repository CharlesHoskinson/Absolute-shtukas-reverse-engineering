from check_absolute import cost
from check_filtered import phi
from fractions import Fraction as Q
from random import Random

def bound(a,s,t):
    if a<=min(s,t):return 0
    if t==0:
        return 1 if a==1 or (s>=1 and a==2) else 2
    if s==0:
        return (a+1)//2 + int((a+1)//2>t)
    if t==1:return 1 if a==2 else 2
    if s==1 and a==3:return 1
    return 1+max(0,a-s)//2+int(a>t)
rng=Random(111)
for l,f0 in [(3,0),(3,1),(5,1)]:
    f=phi(l,f0)
    for u in [0,1]:
        for s in ([99] if f==1 else [0,1,2,3,99]):
            for t in [0,1,2,3,99]:
                for j in range(3):
                    A=[0]+[(rng.randrange(8)*2**s if s<99 else 0) for _ in range(f-1)]
                    B=[(rng.randrange(8)*2**t if t<99 else 0) for _ in range(f)]
                    if s<99:A[1]|=2**s
                    if t<99:B[0]|=2**t
                    C=[[tuple(A+B)]]
                    ds,x=cost(2,l,f0,2,u,C,9,False)
                    for a,d in enumerate(ds):
                        assert 0<=d<=f*bound(a,s,t),(s,t,l,f0,u,C,ds,a)
                    if j==0:assert cost(2,l,f0,2,u,C,3,True)[0]==ds[:4]
                    k=min(s,t)
                    theta=Q(int(t<s),2)
                    low=sum((1-theta if (a-k)%2 else theta)/4**a for a in range(k+1,10))
                    assert 0<=x-low<=Q(1,6),(s,t,u,C,x,low)
        print('Tested residue degree',f,'and pi^2=2(1+u*pi), u =',u,flush=True)
for s,t in [(1,0),(0,0),(0,1),(1,1),(1,2),(1,3),(2,2)]:
    print(s,t,[bound(a,s,t) for a in range(1,8)],flush=True)
