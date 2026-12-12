from math import gcd,isqrt,prod
def sf(x):
    return all(x%(a*a) for a in range(2,isqrt(x)+1))
def prime(x):
    return x>=2 and all(x%a for a in range(2,isqrt(x)+1))
# Product in Z[alpha] with alpha^2=-b alpha-T^2.
def mul(a,c):
    x,y=a
    z,w=c
    return x*z-y*w*T*T,x*w+y*z-b*y*w
cases=nondiv=0
for m,n in [(1,2),(1,3),(2,4),(2,5),(3,6),(3,7),(4,8),(4,9)]:
 for p in (11,13,17):
    k=2*m
    v=2**m
    T=p**n
    L=p**(2*n-k)+v*v*p**k
    for b in range(1,T+1,4):
        U=L+v*b
        if gcd(U,p*L*(L*L-4*v*v*T*T))!=1:continue
        if all(map(sf,[2*T+b,2*T-b,U])):break
    else:raise AssertionError((m,n,p))
    A=4*T*T-b*b
    assert gcd(U,2*p*b*A)==1
    q=(2*p*p)**m
    assert mul((q,-1),(q+b,1))==(p**k*U,0)
    assert p**(2*n-k)<=U<=(1+v+v*v)*p**(2*n-k)
    if n>k and p>=4**m: assert T>=(4*p*p)**m
    cases+=1
    nondiv+=bool((2*n)%m)
    if p==11:print(k,n,p,b,U)
print('norm and mark cases',cases,'including nondivisibility',nondiv)
# Test odd obstruction with a small explicit auxiliary prime found by residue search.
for B in (3,5,10,20):
    for l in range(B+1,100000):
        if prime(l) and all(pow(x,(l-1)//2,l)==1 for x in range(1,B+1)):break
    else:raise AssertionError(B)
    p=next(q for q in range(3*l,6*l) if prime(q) and pow(q,(l-1)//2,l)==l-1)
    T=p**2
    for b in range((2*T+l)%(l*l),T+1,l*l):
        if b%2 and b%p and sf(2*T-b) and sf(2*T+b):break
    else:raise AssertionError(l)
    assert (4*T*T-b*b)%(l*l) and (4*T*T-b*b)%l==0
    for k in range(1,10):
        for z in range(1,B+1):
            assert pow(z*pow(p,-k,l),(l-1)//2,l)==(l-1 if k%2 else 1)
    print('B ell p b',B,l,p,b)
    for z in range(1,B+1):
        for y in range(1,B+1):
            # Remove ell^2 before reducing. A large square at a unit also disappears.
            N=z*y*l*l*(l+1)**2
            assert pow((N//(l*l))*pow(p,-3,l),(l-1)//2,l)==l-1
    # Odd valuation at the nonsquare p removes the contradiction.
    assert pow(p*pow(p,-3,l),(l-1)//2,l)==1
    print('removed factor square-class controls',B*B)
