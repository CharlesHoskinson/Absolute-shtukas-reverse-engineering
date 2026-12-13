"""Finite checks for the two-direction calculation and the analytic frame."""
from fractions import Fraction as Q
from math import comb,ceil
from itertools import product
from sympy import Matrix, Rational, binomial

def tails(m,beta,g):
    # Minimum distinct-tail cost by assignment with monotone matching.
    # In the finite triangular case j<=i, later slots at j cost one more.
    b=[ceil(beta*i) for i in range(m+1)]
    s=[g*i+(beta-g)*m/2 for i in range(m+1)]
    slots=[0]*(m+1)
    value=0
    for i,n in enumerate(b):
        for _ in range(n):
            j=min(range(i+1),key=lambda j:slots[j]-g*j)
            value+=slots[j]+g*(i-j)
            slots[j]+=1
    dual=sum(s[i]*n-sum(s[i]-t for t in range(ceil(s[i]))) for i,n in enumerate(b))
    assert value>=dual
    loss=sum(n*(n-1)//2 for n in b)-value
    variance=(beta-g)**2*sum((Q(i)-Q(m,2))**2 for i in range(m+1))/2
    assert variance==(beta-g)**2*m*(m+1)*(m+2)/24
    assert loss<=variance+sum(s)+m+1
    if g==beta:
        assert loss==0
    if g==0:
        assert value==sum(t//(m+1) for t in range(sum(b)))
    if m<=4:
        # Independent enumeration by input occupancy.
        def costs(i,used,acc):
            if i==m:
                n=sum(b)-used
                yield acc+n*(n-1)//2-g*i*n
                return
            for n in range(max(0,sum(b[:i+1])-used),sum(b)-used+1):
                yield from costs(i+1,used+n,acc+n*(n-1)//2-g*i*n)
        assert value==min(costs(0,0,0))+g*sum(i*n for i,n in enumerate(b))

def frame(k,gamma):
    # In an adapted basis take B(T)=A diag(T^u,T^v) A^-1.
    # Reconstruct retained Taylor rows and compare with direct powers.
    u,v=Rational(-1,3),Rational(1,3)
    A=Matrix([[1,1],[1,-1]])
    def power(M):
        return Matrix(k+1,k+1,lambda i,j:sum(comb(j,r)*comb(k-j,i-r)*
            M[0,0]**r*M[1,0]**(j-r)*M[0,1]**(i-r)*M[1,1]**(k-j-i+r)
            for r in range(max(0,i-k+j),min(i,j)+1)))
    S=power(A)
    L=[ceil(gamma*i) for i in range(k+1)]
    weights=[u*j+v*(k-j) for j in range(k+1)]
    P=[S*Matrix.diag(*[binomial(w,l) for w in weights])*S.inv() for l in range(max(L))]
    rows=[(i,l) for i in range(k+1) for l in range(L[i])]
    for i,l in rows:
        for t in range(l+1):
            assert all(P[l-t][i,j]==0 for j in range(k+1) if t>=L[j])
    B=Matrix([[P[l-t][i,j] if l>=t else 0 for j,t in rows] for i,l in rows])
    assert B.det()==1
    for n in (-k,0,k):
        assert B*Matrix([[S[i,j]*binomial(n,l) for j in range(k+1)] for i,l in rows])==Matrix(
          [[S[i,j]*binomial(n+weights[j],l) for j in range(k+1)] for i,l in rows])

def blocks(k,d):
    r=comb(k+d-1,d-1)
    def count(m):
        return int(m==k) if d==2 else comb(k-m+d-3,d-3)
    D=Q(r*k*(k+d),d*(d+1))
    assert sum(count(m)*m*(m+1)*(m+2) for m in range(k+1))==6*D
    assert sum(count(m)*m*m*(m+1) for m in range(k+1))==6*D-4*Q(r*k,d)

if __name__=='__main__':
    for m,beta in product(range(1,18),(Q(1,5),Q(1,2),Q(2,3),Q(1))):
        for g in (0*beta,beta/4,beta/2,beta):
            tails(m,beta,g)
    for k,d in product(range(1,30),range(2,10)):
        blocks(k,d)
    for k,gamma in product(range(2,7),(Q(1,3),Q(2,3),Q(1))):
        frame(k,gamma)
    print('Tail assignment, variance, block sums and varying-frame jets checked.')

def endpoint():
    for d in range(2,9):
        for alpha in (Q(1,7),Q(1,2),Q(9,10),Q(1)):
            for beta in (alpha/5,alpha/2):
                for e in range(1,13):
                    for diff in range(-1,14):
                        change=min(alpha*e,diff)-min((alpha-beta)*e,diff)
                        assert 0<=change<=beta*e
                # Signed correction for a close embedding with positive log modulus.
                C=Q(d+1,d)
                assert -C*beta*(alpha+beta)+C*beta**2/2+beta**2<=beta**2/2
                assert C*beta**2/2-beta**2<=0
    assert -Q(3,2)*Q(4,5)*(Q(1,20)+Q(4,5))+Q(7,4)*Q(4,5)**2>0
    print('Critical weight changes and close-embedding signs checked.')

if __name__=='__main__':
    endpoint()
