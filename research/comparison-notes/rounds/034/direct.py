"""Check projected shadows directly against the original tame equations."""
from projected import *
def direct(E,ph):
    N=1024
    rows=[]
    data={}
    names=[]
    for p in PLACES:
        gs,M=matrix(p,1,N)
        A,rhs=M[:],[0]*len(M)
        C=[[0]*35 for _ in rhs]
        s,o,inputs=next(configs(p,ph))
        for j,y in enumerate(inputs):
            V,P=E(y)
            if j==0 and p:
                i=int(p in [7,17])
                data[p]=(i,P[i])
            assert tuple(dot(r,V)%32 for r in PROJECTIONS[:3])==tuple(x%32 for x in P)
            for k,(r,v) in enumerate(zip(PROJECTIONS,(*P,4*V[1],4*V[3]))):
                A.append([0]*(5*j)+[16*t for t in r]+[0]*(5*(len(gs)-j-1)))
                rhs.append(v*16%N)
                C.append([int(i==k)*local_character(a,p)[j] for i in range(5) for a in U])
        L,ds,R=diagonalize(A,N)
        start=len(rows)
        for i,(r,d) in enumerate(zip(L,ds)):
            v=dot(r,rhs)%d
            if d<N:
                assert not v
                continue
            assert v%512==0
            eq=(v//512)<<35
            for j,col in enumerate(zip(*C)):
                eq|=(dot(r,col)%2)<<j
            if eq:
                rows.append(eq)
                names.append((p,i))
        print('equations',p,len(rows)-start)
    basis=binary_rref(rows,35)
    assert len(basis)==26
    sol=list(binary_solutions(basis,35))
    assert len(sol)==len({x>>21 for x in sol})==512
    for p,(i,v) in data.items():
        assert v%32==0
        mask=sum(local_character(a,p)[0]<<(7*i+j) for j,a in enumerate(U))
        vals={((v//32)^parity(mask&x)) for x in sol}
        print('R',p,'offset',v,'mask',hex(mask),'bits',sorted(vals))
        if p in (5,43):
            assert vals=={1}
            target=mask|((1^(v//32))<<35)
            # Express the forced row as an XOR of original local constraints.
            dual=[sum(((r>>i)&1)<<j for j,r in enumerate(rows))|(((target>>i)&1)<<len(rows)) for i in range(36)]
            z=next(binary_solutions(binary_rref(dual,len(rows)),len(rows)))
            t=0
            for j,r in enumerate(rows):
                if z>>j&1:t^=r
            assert t==target
            print('witness',[(names[j],hex(r)) for j,r in enumerate(rows) if z>>j&1])
    out=constraints(E,ph)
    assert {x>>21: [squareclass(x>>(7*j)&127) for j in range(5)] for x in sol}=={k:a for k,(a,b) in out.items()}
    print('all 512 projected assignments agree')
if __name__=='__main__':
 ref,elem,pr,E=build()
 direct(E,ir.quadratic_phases())
