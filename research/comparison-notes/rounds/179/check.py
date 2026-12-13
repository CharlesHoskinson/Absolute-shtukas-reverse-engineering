"""Exact finite tests of the exterior Taylor argument. Standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import ceil,comb,floor

def assignments(m,beta):
    slots=[ceil(beta*i) for i in range(m+1)]
    # Retain arbitrary subsets. Keeping the largest orders for a given count
    # gives the smallest cost. Count choices with the same profile only once.
    for counts in product(*(range(n+1) for n in slots)):
        missing=sum(slots)-sum(counts)
        if missing>2:continue
        demand=sorted(i for i,n in enumerate(counts) for _ in range(n))
        # |i-j| is Monge, so sorted matching minimizes the transport cost.
        dp={0:Q(0)}
        for j in range(m+1):
            new={}
            for n,prev in dp.items():
                cost=prev
                for r in range(len(demand)-n+1):
                    if r:cost+=r-1+beta*abs(demand[n+r-1]-j)
                    if n+r not in new or cost<new[n+r]:new[n+r]=cost
            dp=new
        orders=sum(sum(range(b-c,b)) for b,c in zip(slots,counts))
        assert dp[len(demand)]-orders>=-beta*m*missing

def minmaxminor(mat,p):
    # Pivoting at minimal valuation makes row and column elimination integral.
    # The pivot product gives the determinantal ideal of the maximal minors.
    def v(n):
        def val(a):
            e=0
            while a%p==0:e+=1;a//=p
            return e
        return val(n.numerator)-val(n.denominator)
    total=0
    while mat:
        x,i,j=min((v(a),i,j) for i,row in enumerate(mat) for j,a in enumerate(row) if a)
        mat[0],mat[i]=mat[i],mat[0]
        row=mat[0]
        mat=[[a-b[j]*row[h]/row[j] for h,a in enumerate(b) if h!=j] for b in mat[1:]]
        total+=x
    return total

def matrix(m,alpha,beta,e,rho,swap):
    # Formal uniformizer specialized to the prime 101. Denominator 12 clears
    # all fractional exponents. Extra binomial divisibility can only help.
    p=101
    def power(y):
        assert int(y*12)==y*12
        return Q(p)**int(12*y)
    def cell(i,l,j,t):
        if j>i:return Q(0)
        h=m-j if swap else j
        a=ceil(alpha*h)
        return comb(m-j,i-j)*comb(a+t,l)*power((i-j)*rho+e*(a+t-l-alpha*h))
    mat=[[cell(i,l,j,t) for j in range(m+1) for t in range(ceil(m*beta)+1)]
         for i in range(m+1) for l in range(ceil(i*beta))]
    return minmaxminor(mat,p)

for m in range(2,7):
    for beta in [Q(1,4),Q(1,3),Q(1,2)]:assignments(m,beta)
    for alpha,beta,e in [(Q(1,2),Q(1,4),1),(Q(1,3),Q(1,3),1),(Q(1,4),Q(1,12),3)]:
        gap=abs(e*alpha-round(e*alpha))
        assert gap>=beta*e
        for swap in (False,True):assert matrix(m,alpha,beta,e,gap,swap)>=0
bad=matrix(6,Q(1,2),Q(1,2),2,Q(0),False)
assert bad<0
print('Resonant control, formal maximal-minor order:',Q(bad,12))

def testweights(depths,J,S):
    # Exact model with integer log weights. Locate the first threshold and
    # partition the averaging interval at all resonance endpoints.
    F=lambda t:t*J+sum(floor(t*e)*w for e,w in depths)
    A=J+sum(e*w for e,w in depths)
    cuts=sorted({Q(i,e) for e,w in depths for i in range(1,S+2)}|{Q(0),Q(S+1)})
    for a,b in zip(cuts,cuts[1:]):
        if F(a)>=S:t=a;break
        if J and F(a)+J*(b-a)>=S:t=a+Q(S-F(a),J);break
    assert F(t)>=S and t*A<=S+sum(w for e,w in depths)
    assert t*J+sum(t*e*w/2 for e,w in depths if t*e>=2)<=S
    rho=Q(1,101)
    for e,w in depths:
        if t*e>=2:continue
        length=sum(max(0,min(2*t,Q(j,e)/(1-rho))-max(t,Q(j,e)/(1+rho))) for j in range(1,6))
        assert length<=20*rho*t
for S in range(1,32):
    for J in (0,1,10):
        for ds in ([(1,4),(11,2),(50,1)],[(3,7)],[(1,5),(2,3),(4,11),(8,7)]):
            testweights(ds,J,S)
    testweights([],1,S)
print('Tail assignments, both pivots, deleted rows and weight selection checked.')
