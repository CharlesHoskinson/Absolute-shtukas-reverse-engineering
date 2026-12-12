from places import *
def constraints(E,ph):
    ans=[]
    free={}
    for p in PLACES:
        G,A=matrix(p,1,1<<20)
        L,ds,R=diagonalize(A,1<<20)
        B=[[a//d%64 for a in row] for row,d in zip(matmul(L,A,1<<20),ds) if d<1<<20]
        n=len(G)
        # Vector space of changes preserving all three pure projections and odd reductions.
        cols=[]
        for j in range(n):
            for i,step in ((1,16),(3,16),(2,32)):
                cols.append([step*int(a==5*j+i) for a in range(5*n)])
        M=[[dot(r,v)%64 for v in cols] for r in B]
        H,div,_=diagonalize(M,64)
        def xi(value,p):return local_character(value,p)
        def vec(k):
            vals=[0]*5
            if k>=0:vals[k]=1
            a,b,c1,d,e=vals
            return [32*a,8*d,16*(c1-a-b-d-e),8*e,32*b]
        C=[[h*t for t in xi(value,p) for h in vec(i)] for i in range(5) for value in U]
        prev=None
        for s,o,x in configs(p,ph):
            v=[]
            for y in x:
                z,(a,b,c1)=E(y)
                d,e=z[1],z[3]
                v.extend([a,d,(11*((c1-a-b-4*d-4*e)//2))%32,e,b])
            rhs=[]
            for col in C+[v]:
                rhs.append([dot(r,[dot(row,col) for row in B])%d for r,d in zip(H,div)])
            eq=[]
            for row,d in zip(zip(*rhs),div):
                assert all(2*a%d==0 for a in row),(p,row,d)
                if any(row):eq.append(sum(int(a!=0)<<i for i,a in enumerate(row)))
            bb=binary_rref(eq,35)
            assert prev is None or bb==prev
            prev=bb
            if p:free[p]=(E(x[0])[1][1 if p in (7,17) else 0],1 if p in (7,17) else 0)
        ans.extend(eq)
        print('local rank',p,len(prev))
    basis=binary_rref(ans,35)
    sol=list(binary_solutions(basis,35))
    print('rank',len(basis),'solutions',len(sol),'odd pairs',len(set(x>>21 for x in sol)))
    out={}
    for x in sol:
        row=[squareclass(x>>(7*j)&127) for j in range(5)]
        bits=tuple((a+32*local_character(row[i],p)[0])%64 for p,(a,i) in free.items())
        key=x>>21
        assert key not in out
        out[key]=(row,bits)
    print('free distributions',Counter(b for r,b in out.values()))
    for a,b in [(51,14),(6,14),(10,14),(6,210),(10,210)]:
        print(a,b,out.get(pair_mask(a,b)))
    return out
if __name__=='__main__':
 ref,elem,pr,E=build()
 ph=ir.quadratic_phases()
 constraints(E,ph)
