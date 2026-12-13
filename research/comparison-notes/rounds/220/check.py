from math import gcd,lcm,isqrt
from sympy import factorint,integer_nthroot
from sympy.ntheory.modular import crt

def rad(n):
    from math import prod
    return prod(map(int,factorint(n)))

def model(m,p,a):
    d=3**(4*m)
    # α=9/10 for the interval, with a chosen separately.
    J=integer_nthroot(d**9,10)[0]+1
    x,h=map(int,crt([32,3,p**a],[d+16,1,d]))
    for j in range(J+(x-J)%h,2*J,h):
        if (d-j)%p**(a+1)==0:continue
        A,B=(d-j)//2,(d+j)//2
        C=A*A-A*B+B*B
        if A*B*C//rad(A*B*C)!=4*p**(a-1):continue
        L,R,H,u=B**3,A**3,d*C,B*C
        assert L+R==H and gcd(L,H)==1 and 0<u<L
        assert H-u==A*C and L-u==A*B*j and gcd(j,A*B*C)==1
        assert R%16==0 and u%(rad(L)*rad(H))==0
        assert (H-u)%(4*rad(R)*rad(H))==0
        E=lcm(u,L-u,H-u)
        assert E==A*B*C*j
        P=rad(L*R*H)
        assert 4*P>H
        W=L*R*H*E
        assert gcd(W,P**W.bit_length())==L*R*H*P*4*p**(a-1)
        assert W!=L*R*H*P*4*p**(a-1)
        print('D, p, a, j, depth quotient:',d,p,a,j,4*p**(a-1))
        return
    raise AssertionError('no witness')

for args in [(4,5,2),(5,5,2),(6,7,2),(7,5,3)]:model(*args)

# Broaden r to arbitrary integers >1 so the injection has many tests.
seen_large=False
for m in (1,2):
    d=3**(4*m)
    roots={}
    for j in range(1,d//3,2):
        if j%3==0:continue
        C=(d*d+3*j*j)//12
        for r in range(2,isqrt(C)+1):
            if C%(r*r):continue
            seen_large |= r**3>d*d
            n=C//(r*r)
            v=j*pow(r,-1,d*d//3)%(d*d//3)
            assert (v*v-4*n)%(d*d//3)==0
            bucket=roots.setdefault(n,{})
            assert v not in bucket
            bucket[v]=(j,r)
            assert len(bucket)<=2
    print('Injection tested at D =',d,'above cutoff so far:',seen_large)
# A large prime square in the cubic factor, found by lifting a root of -3.
from sympy import isprime
d,j,r=3**16,4898341,151027
assert isprime(r) and r**3>d*d and 3*j<d and j%3!=0
n,rem=divmod(d*d+3*j*j,12*r*r)
assert not rem
v=j*pow(r,-1,d*d//3)%(d*d//3)
assert (v*v-4*n)%(d*d//3)==0
assert 0<j*r<d*d//3
print('Above-cutoff prime witness, D, j, r, n:',d,j,r,n)
