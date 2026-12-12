from math import isqrt
def build(n,a=3):
    u,v=[0]*(n+1),[1]+[0]*n
    for _ in range(n):
        u,v=v,[-u[0]]+[x-y for x,y in zip(v,u[1:])]
    return [2*x-y-a*z for x,y,z in zip(v,[0]+u,u)]
def value(f,x):
    return sum(t*x**i for i,t in enumerate(f))
def disc(f):
    n=len(f)-1
    assert f[n]==1
    s=[n]
    for k in range(1,2*n-1):
        s.append(-sum(f[n-i]*s[k-i] for i in range(1,min(k,n+1)))-(k*f[n-k] if k<=n else 0))
    A=[s[j:j+n] for j in range(n)]
    d=1
    for k in range(n-1):
        t=A[k][k]
        assert t>0
        for i in range(k+1,n):
            for j in range(k+1,n):
                A[i][j],r=divmod(A[i][j]*t-A[i][k]*A[k][j],d)
                assert not r
        d=t
    return A[-1][-1]
ns=[]
for p in range(5,80):
    if any(p%j==0 for j in range(2,isqrt(p)+1)): continue
    f=build(p)
    d=disc(f)
    assert 0<d<=(4*p)**p*16**(p-1) and d%3 and f[0]%3==0
    assert value(f,-2)==-2-3*p and value(f,2)==2-3*p and value(f,4)>0
    ns.append(p)
    print(p,d.bit_length(),d%3)
assert build(5)==[-3,5,9,-5,-3,1]
assert build(5,0)[0]==0 and value(build(5,0),2)>0
assert disc(build(3))%3==0
print(len(ns),'prime degrees, two excluded controls (zero perturbation and p=3)')
def table(p):
    out=[]
    for x in range(7):
        u,v,du,dv=0,1,0,0
        for _ in range(p):
            u,v,du,dv=v,(x*v-u)%7,dv,(v+x*dv-du)%7
        out.append(((2*v-(x+3)*u)%7,(2*dv-u-(x+3)*du)%7))
    return out
for n in range(11,3400,336):
    a=table(n)
    assert [v for v,d in a]==[3,4,4,1,0,0,2] and a[5][1]==4
    assert [x for x in range(7) if (n*(13-x*x)-3*x)%7==0]==[3,5]
    assert all(v or d for v,d in a)
assert [v for v,d in table(11+48)]!=[3,4,4,1,0,0,2]
print('11 recurrence tables mod 7, endpoint derivative and wrong-period control')
from fractions import Fraction as Q
from math import prod
for n in range(4,21):
    pairs=[(i,j) for j in range(n) for i in range(j)]
    D=n*(n-1)**2
    assert sum(2*(i+j) for i,j in pairs)==D
    for x in [Q(2,3),Q(-5,4),Q(7,3)]:
        def V(y):return prod(y**(2*j)-y**(2*i) for i,j in pairs)
        assert abs(V(1/x)*x**D)==abs(V(x))
        assert abs(V(x)/max(1,abs(x))**D)**4<=Q(1,2)**(n*(n-2))
    assert V(Q(-1))==0
print('51 Vandermonde normalizations, half-interval bounds and torsion controls')
