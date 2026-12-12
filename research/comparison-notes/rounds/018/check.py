"""Exercise the quotient homotopies on each basis vector over integer specializations.
The geometric and general module claims are proved separately in Result.md.
"""
from itertools import product
from collections import defaultdict

def apply(z,contract):
    out=defaultdict(int)
    for (j,i,s),a in z.items():
        for jj,ii,col in ([(j+1,i,u)] if contract else [(j-1,i,x),(j,i-1,y)]):
            if jj<1 or ii<0:
                continue
            for k,c in enumerate(col):
                bit=1<<k
                if bool(bit&s)!=contract:
                    continue
                sign=(-1)**((s&(bit-1)).bit_count())
                out[jj,ii,s^bit]+=sign*c*a*(B if contract else 1)
    return {b:a%B**b[0] for b,a in out.items() if a%B**b[0]}

count=0
for p,n,v in product((3,5),(1,2),(1,2,5)):
    M=p**n
    N=n*M
    D=v*M
    L=2*N-min(N,v)
    r=3
    B=r**D
    for f in (0,1,9):
        x=(r**N,0,-f)
        y=(r**v,r**N,0)
        for u,cost in [((r**(N-min(N,v)),-r**(v-min(N,v)),0),r**(D+L)),((0,0,-1),f*B)]:
            for q in range(1,9):
                for j,s in product(range(1,q+1),range(8)):
                    i=q-j-s.bit_count()
                    if i<0:
                        continue
                    key=(j,i,s)
                    z={key:1}
                    dz=apply(z,False)
                    assert not apply(dz,False)
                    a=apply(dz,True)
                    b=apply(apply(z,True),False)
                    for t in a.keys()|b.keys()|{key}:
                        assert (a.get(t,0)+b.get(t,0)-(cost if t==key else 0))%B**t[0]==0
                    count+=1
    if p==5:
        print('M,v',M,v,'ambient/base exponents at q=2,3,4',
              [(min(q*D,D+L),min((q-1)*D,D+L)) for q in (2,3,4)])
print('basis checks',count)
