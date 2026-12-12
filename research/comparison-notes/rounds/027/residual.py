"""AT-1 dual residual strict-off-two test. Standard library only."""
from math import comb,prod
from fractions import Fraction as Q
from itertools import product

U=(-1,2,3,5,7,17,43)
L=Q(96,215)
# Maps from global primal vectors to local (toric,top) vectors.
places={3:(L,(0,1,1,0)),5:(1/L,(0,1,1,-1)),7:(1-L,(1,0,0,1)),
        17:(1-L,(1,0,0,1)),43:(1/L,(0,1,1,-1))}

def pack(values):
    return sum((x%2)<<i for i,x in enumerate(values))

def dot(x,y):
    return (x&y).bit_count()%2

def basis(cols):
    piv={}
    for c in cols:
        for i in sorted(piv):
            if c>>i&1:c^=piv[i]
        if c:
            i=(c&-c).bit_length()-1
            for j in piv:
                if piv[j]>>i&1:piv[j]^=c
            piv[i]=c
    return [piv[i] for i in sorted(piv)]

def kernel(rows,n):
    rows=basis(rows)
    piv=[(r&-r).bit_length()-1 for r in rows]
    return [(1<<j)+sum(((r>>j)&1)<<i for r,i in zip(rows,piv))
            for j in range(n) if j not in piv]

def sym4(B):
    a,b,c,d=B
    return [[sum(comb(4-j,s)*comb(j,t)*a**(4-j-s)*c**s*b**(j-t)*d**t
                 for s in range(5-j) for t in range(j+1) if s+t==i)
             for j in range(5)] for i in range(5)]

def local_torsion(p):
    # Columns of transpose action minus identity. Saturate over Z_2.
    cols=[]
    for i in range(4):
        col=[int(i==j)*(p**(4-i)-1) for j in range(5)]
        col+=[comb(j,i)*2**(j-i) if j>i else 0 for j in range(5)]
        cols.append(col)
    while True:
        rows=[pack(r) for r in zip(*cols)]
        dep=kernel(rows,4)
        if not dep:break
        rel=dep[0]
        i=(rel&-rel).bit_length()-1
        v=[sum(x for j,x in enumerate(row) if rel>>j&1) for row in zip(*cols)]
        assert all(x%2==0 for x in v)
        cols[i]=[x//2 for x in v]
    return basis(map(pack,cols))

def split(a,p):
    a=Q(a);v=0
    while a.numerator%p==0:a/=p;v+=1
    while a.denominator%p==0:a*=p;v-=1
    return v,a.numerator*pow(a.denominator,-1,p)%p

def character(a,p,t):
    v,r=split(a,p)
    e,u=split(t,p)
    assert e==1
    return (int(pow(r*pow(u,-v,p)%p,(p-1)//2,p)!=1),v%2)

def match(p,B,t):
    a,b,c,d=B
    det=a*d-c*b
    g=[x//det*((p-1)//2)%2 for x in (a*d,b*d,-a*c,-b*c)]
    return (g[1],g[2],g[0]^g[3])==tuple(character(x,p,t)[0] for x in (1-L,L,-1))

def dy(a):
    v,_=split(a,2)
    a=Q(a)/2**v
    u=a.numerator*pow(a.denominator,-1,8)%8
    return pack([u%4==3,v,u in (3,5)])

def show(c,width,gens):
    return tuple(prod(x for i,x in enumerate(gens) if c>>(j*width+i)&1) for j in range(5))

def evaluate(cols,x):
    y=0
    for i,v in enumerate(cols):
        if x>>i&1:y^=v
    return y

def hilbert(x,y):
    return dot(x,(y&1)|((y&2)<<1)|((y&4)>>1))

def marks(y):
    a,b=y&7,y>>12&7
    return pack([hilbert(a,dy(10)),hilbert(a,dy(5))^hilbert(b,dy(-5)),hilbert(b,dy(2))])

def main():
    rows=[]
    strict=[]
    for p,(cusp,B) in places.items():
        D=local_torsion(p)
        S=sym4(B)
        # local covector l pulls back to l S in global coordinates
        C=basis(pack(dot(x>>k,pack(col)) for k in (0,5) for col in zip(*S)) for x in D)
        tests=[]
        assert len(D)==len(C)==4
        for sign in (1,-1):
            t=sign*cusp/16
            if not match(p,B,t):continue
            cols=[sum(x<<(5*i+j) for i,x in enumerate(character(a,p,t))) for j in range(5) for a in U]
            if not tests:strict.extend(pack((c>>i)&1 for c in cols) for i in range(10))
            tests.append(basis(pack(dot(r,c) for c in cols) for r in kernel(C,10)))
        assert tests and all(eq==tests[0] for eq in tests)
        rows+=tests[0]
        print(p,'torsion',D,'constraints',len(tests[0]),'running rank',len(basis(rows)))
    print('before real',35-len(basis(rows)))
    rows+=[1<<(7*j) for j in (0,2,4)]
    Y=kernel(rows,35)
    cols=[dy(a)<<(3*j) for j in range(5) for a in U]
    W=basis(evaluate(cols,y) for y in Y)
    # CB72 integral torsion reductions on the global dual.
    X=sum(1<<U.index(a) for a in (2,3,5,43))
    Yc=sum(1<<U.index(a) for a in (7,17,5,43))
    G=[Yc<<7,1<<7,(X<<7)^(Yc<<21),1<<21,X<<21]
    D2=basis(evaluate(cols,g) for g in G)
    assert len(basis(G))==5 and all(not dot(g,r) for g in G for r in rows)
    assert len(D2)==4 and len(basis(D2+[2<<3,2<<9]))==6
    assert len(Y)==11 and W==[1<<i for i in (3,4,5,9,10,11)]
    assert not any(marks(w) for w in W)
    assert all(not y & (127 | 127<<14 | 127<<28) for y in Y)
    strict.extend(1<<(7*j) for j in range(5))
    print('strict off 2',len(kernel(strict,35)),'torsion ranks global, local',len(G),len(D2))
    print('Y',len(Y),'dyadic',len(W),'pairings',basis(marks(w) for w in W))
    for y in Y:
        w=evaluate(cols,y)
        print(show(y,7,U),show(w,3,(-1,2,5)),marks(w))
    print('dyadic rref')
    for w in W:print(show(w,3,(-1,2,5)),marks(w))
if __name__=='__main__':main()
