from math import comb
from itertools import product
def mm(A,B,p):
    return [[sum(a*b for a,b in zip(row,col))%p for col in zip(*B)] for row in A]
def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]
def gauss(A,p):
    n=len(A)
    M=[r+s for r,s in zip(A,eye(n))]
    k=0
    for j in range(n):
        u=next((i for i in range(k,n) if M[i][j]%p),None)
        if u is None:continue
        M[k],M[u]=M[u],M[k]
        v=pow(M[k][j],-1,p)
        M[k]=[x*v%p for x in M[k]]
        for i in range(n):
            if i!=k:
                M[i]=[(x-y*M[i][j])%p for x,y in zip(M[i],M[k])]
        k+=1
    return k,[row[n:] for row in M]
def correction(t,c,m,nu,p):
    n=m*nu
    def matrix(z,w):
        return [[sum(a*comb(k,h+u)*comb(h+u,h)*(j+z)**(k-h-u)
            for u,a in enumerate(w) if k>=h+u)%p for k in range(n)]
            for j in range(m) for h in range(nu)]
    E=matrix(0,[1])
    r,I=gauss(E,p)
    assert r==n and mm(E,I,p)==eye(n)
    return mm(matrix(t,c),I,p)
def discrepancy(R,t,nu,p):
    # A graph line with column (1,X^p), constant projection to the first coordinate.
    # Higher Taylor coefficients through p-1 vanish.
    return gauss([[r*((j//nu)**p-(i//nu+t)**p)%p for j,r in enumerate(row)]
                  for i,row in enumerate(R)],p)[0]
for p,m,nu,b in [(5,4,4,2),(7,5,5,3),(11,6,6,3)]:
    n=m*nu
    assert nu+b-1<=p<n
    ranks=[]
    for t in (0,13,-26,39):
        ell=13
        c=[pow(-t,u,ell**b) for u in range(b)]
        assert correction(t,c,m,nu,ell**b)==eye(n)
        if t:
            assert correction(t,[1],m,nu,ell**b)!=eye(n)
        for w in [c]+[[1]+list(a) for a in product(range(3),repeat=b-1)]:
            R=correction(t,w,m,nu,p)
            assert gauss(R,p)[0]==n
            ranks.append(discrepancy(R,t,nu,p))
    assert max(ranks)<=p
    print('p,m,nu,precision',p,m,nu,b,'blocks',len(ranks),'max rank',max(ranks),'bound',p)
    assert gauss(correction(0,[0,1],m,nu,p),p)[0]<n
# Negative control: exceeding the sample depth destroys the zero-enlargement argument.
p,m,nu=5,4,5
bad=discrepancy(correction(0,[1,0,0,0,0,1],m,nu,p),0,nu,p)
print('insufficient depth, actual rank',bad,'claimed bound without depth',p)
assert bad>p

# A single integer permutation edge in a shape with repeated weights.
def step(i,j,t):
    A=eye(5)
    A[i][j]=t
    return A
def mul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def inv(A):
    M=eye(5)
    for i in reversed(range(5)):
        for j in range(i+1,5):
            M[i][j]=-sum(A[i][k]*M[k][j] for k in range(i+1,j+1))
    return M
wt=[0,1,1,2,3]
def word(i,j,t,l):
    if wt[j]-wt[i]<=1:return [(i,j,t)]
    h=wt.index(wt[i]+1)
    u=[(i,h,l)]
    v=word(h,j,t//l,l)
    return u+v+[(i,h,-l)]+[(a,b,-x) for a,b,x in reversed(v)]
for l in (3,5,7):
    for z in range(-10,11):
        U=[[int(i==j)+(z+i+2*j if i<j else 0) for j in range(5)] for i in range(5)]
        V=[[U[i][j]+(l**3*(i-j+z) if i<j else 0) for j in range(5)] for i in range(5)]
        W=mul(inv(U),V)
        T=U
        for i in reversed(range(4)):
            for j in range(i+1,5):
                for a,b,x in word(i,j,W[i][j],l):
                    assert x%l==0 and 0<=wt[b]-wt[a]<=1
                    T=mul(T,step(a,b,x))
        assert T==V
print('63 integral edge repairs with repeated weights')
