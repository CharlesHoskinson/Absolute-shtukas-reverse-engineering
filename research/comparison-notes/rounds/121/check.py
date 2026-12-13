"""Exact depth-two ghost tests in the pinned IR71 implementation."""
from check_absolute import cost
from check_filtered import phi
from random import Random

def bound(e,f,r,c):
    if f==1:
        u=min(r,(e-1)*c)
        return u,u
    u=min(r,e*c)
    return u,min(2*r,r+c,e*c)+min(r-u,(e-(f==2))*c)

def witness(e,f,r,c):
    # First use the ramified rows, then fill the constant Frobenius discrepancy.
    # Double each row with a second residue when there is room.
    rows=[(i,j) for i in range(1,e) for j in range(c)]
    if f>1:rows.extend((0,j) for j in range(c))
    Y=[[[0]*(e*f) for _ in range(r)] for _ in range(c)]
    for t in range(min(r,len(rows)+((e-(f==2))*c if f>1 else 0))):
        layer,row=rows[t%len(rows)]
        Y[row][t][layer*f+(layer==0)+t//len(rows)]=1
    if f>1 and r<=len(rows):
        # Force constant rank min(r,c) without removing ramified pivots.
        for j in range(min(c,r)):
            Y[j][j][1]=1
    return [[tuple(v) for v in line] for line in Y]

rng=Random(121)
for p,l,a,e in [(2,3,0,2),(2,3,1,2),(2,5,1,2),(3,5,1,3),(3,2,0,3),(3,2,2,2),(3,2,2,3)]:
    f=phi(l,a)
    for c in (1,2):
        for r in sorted({1,c,c+1,(e-1)*c,e*c,e*c+1,2*e*c}):
            u,v=bound(e,f,r,c)
            for t in range(4):
                y=witness(e,f,r,c) if t==0 else [[tuple(rng.randrange(p*p) for _ in range(e*f)) for _ in range(r)] for _ in range(c)]
                ds,_=cost(p,l,a,e,t%2,y,2,direct=(r<=2 and c==1 and t<=1))
                x,z=ds[1:]
                assert x<=f*u and (p-1)*x+z<=f*((p-1)*u+v),(p,e,f,r,c,t,ds,u,v)
                if t==0:assert (x,z)==(f*u,f*v),(p,e,f,r,c,t,ds,u,v)
    print('attainment and upper bound',p,e,f,flush=True)
# A second pole survives despite Frobenius squared being the identity.
chart=witness(2,2,3,1)
assert cost(2,3,1,2,0,chart,2,True)[0]==[0,4,6]
print('Quadratic residue counterexample to the cap ec on the second length:',chart)
