"""Check the two valuations using modular powering, independently of the LTE steps."""
assert pow(5,36,37**2)==1000
assert pow(3,9,37**2)==517
k=3
for a in range(1,33):
    assert 3<=k<3+36*37**(a-1) and k%36==3
    mod=37**a
    assert (8*pow(5,k,mod)-1)%mod==0
    step=36*37**(a-1)
    assert pow(5,step,37*mod)==1+27*mod
    # Euler period of the units modulo 37^(a+1).
    n=4*pow(5,k,36*mod)%(36*mod)
    assert (pow(3,2*n,37*mod)+3)%(37*mod)==0
    if k<=1500:
        n=4*5**k
        assert n%8==4
        assert (pow(3,n,5**(k+2))-1)%5**(k+2) in [j*5**(k+1) for j in range(1,5)]
    lifts=[k+j*step for j in range(37) if (8*pow(5,k+j*step,37*mod)-1)%(37*mod)==0]
    assert len(lifts)==1
    if a<=3: print(a,k,lifts[0])
    k=lifts[0]
print('Both conductor savings verified on the initial lifts. The 37-adic congruence persists.')
