from math import gcd,prod
from itertools import permutations
def det(A):
    return sum((-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*prod(row[j] for row,j in zip(A,p)) for p in permutations(range(3)))
def forms(x,y,z,m):
    c=x*(x-z)*(x-2*z)+y**3
    q=prod(y-i*z for i in range(4))
    dc=(3*x*x-6*x*z+2*z*z,3*y*y,-3*x*x+4*x*z)
    dq=(0,)+tuple(sum((1 if k==1 else -i)*prod(y-j*z for j in range(4) if j!=i) for i in range(4)) for k in (1,2))
    G=[c**m*t**(m+1) for t in (x,y,z)]+[q**m*x]
    G[0]+=q**m*z
    J=[[m*c**(m-1)*dc[j]*t**(m+1)+(m+1)*c**m*t**m*(i==j) for j in range(3)] for i,t in enumerate((x,y,z))]
    for i,t in ((0,z),(3,x)):
        v=[m*q**(m-1)*dq[j]*t+q**m*(j==(2 if i==0 else 0)) for j in range(3)]
        if i:J.append(v)
        else:J[0]=[a+b for a,b in zip(J[0],v)]
    assert all(sum(a*b for a,b in zip(row,(x,y,z)))==(4*m+1)*g for g,row in zip(G,J))
    W=[(-1)**i*det(J[:i]+J[i+1:]) for i in range(4)]
    assert sum(a*b for a,b in zip(G,W))==0
    return gcd(*G),gcd(*W)
n=0
for m in range(2,9):
    for p in (5,7,11,13,17,19,23,29,31,37):
        for a in range(1,13):
            A,B=forms(p,a*p,1,m)
            assert A%p**m==0 and B and B%p**(3*m-1)==0
            n+=1
    assert forms(1,0,0,m)[0]==1
# On y=i the cubic is (x-1)^3-(x-1)+i^3
assert all(4-27*i**6 for i in range(4))
print(n,'plane samples, Euler identity, nonzero minors and divisibility checked')
