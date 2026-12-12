from math import comb,lcm,prod
def valuation(e,p):
    ans=0
    while e%p==0:
        ans+=1
        e//=p
    return ans
N=150
primes=[p for p in range(2,N+1) if all(p%d for d in range(2,p))]
tot=[1]*(N+1)
for p in primes:
    scores=[0]+[m*valuation(m,p) for m in range(1,N+1)]
    best=[0]
    for n in range(1,N+1):
        best.append(max(best[n-m]+scores[m] for m in range(1,n+1)))
        x=1
        witness=[]
        upper=0
        while x<=n:
            witness.extend([x]*((n//x)%p))
            if x>1:upper+=x*(n//x)
            x*=p
        assert sum(witness)==n and sum(scores[m] for m in witness)==upper==best[n]
        tot[n]*=p**upper
L=1
for n in range(1,N+1):
    L=lcm(L,n)
    assert all(L%comb(n,k)==0 for k in range(n+1))
    assert L**n<=tot[n]**2
    assert (tot[n]<L**n)==(n>=3)
assert tot[3]==108>3**3
assert -4*(-9)**3-27*6**2==2**3*3**5
print('Exact optimum and base-p witness for',N*len(primes),'degree/prime pairs, degrees 1..150')
print('exp(n B(n)) for n=1..6',tot[1:7])
