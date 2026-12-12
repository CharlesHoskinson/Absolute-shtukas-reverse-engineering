"""Exact finite sufficient conditions, without enumerating the power families."""
from math import factorial, gcd, prod, isqrt, comb
from fractions import Fraction as F

def primes(n):
    a=bytearray([1])*(n+1)
    for i in range(2,isqrt(n)+1):
        if a[i]:a[i*i::i]=bytes((n-i*i)//i+1)
    return [i for i in range(2,n+1) if a[i]]

r=2
X=2**2048
Q=2**19
M=2*Q**2
d,e=43,47
D=400
B=20
A=5
q=X//B
H=X**A
W=factorial(D)*H*2**(D+1)
P=primes(Q)
assert d in P and e in P and M**max(d,e)<=X
assert 2**r*X**(2*r)<=H
t=prod(p for p in P if p>7 and p not in (d,e) and p*p<=M//20)
assert t>(4*M*M*H)**8
# SC4 excludes all degrees u >= D+1 below M/10 via (M/(3u))^u.
assert M**(D+1)>H*(3*(D+1))**(D+1)
assert D<min(d,e)*(B+1)
p0=[p for p in P if p>=Q//2 and gcd(d*e,p-1)==1]
assert min(p0)-1>max(d,e)*D
t0=prod(p0)
assert t0>max(2*W,X*(factorial(D)*H+W*X**B))
for j in (1,2):
    assert q**(2*j+1)>2**B*2**r*X**(2*j)
print('SC4 and comparison prime products in bits',t.bit_length(),t0.bit_length())
print('degree cap',D,'macro degrees',2,4)
# On |x|<=3X, use the first five macro nodes: each Lagrange factor <=8B.
assert 2*B*q>=X
C=1+5*2**r*(8*B)**4
# C bounds roots after rescaling the unknown by X^2.
J=8*r*r+1
R=F(X,4*(J+1))
centers=[j*X//(J+1) for j in range(1,J+1)]
assert all(y-x>2*R for x,y in zip(centers,centers[1:]))
count=64
step=2**128
extent=(count-1)*step
assert centers[-1]+extent<=X and extent<=R/2
s,k=2,2
N=s*(k+1)
det=F(factorial(N)**2*2**N)*R**(N*k//2)*(C*X**2)**(N*(s-1)//2)*(extent/R)**comb(N,2)
assert det<1
assert 2*r*(k+s-1)*r**2<count
print('determinant below 2^(-%d)'%((det.denominator//det.numerator).bit_length()-1))
print('window count',J,'samples per window',count,'maximum in a common quadratic field',2*r*(k+s-1)*r**2)
# No smallness conclusion on a macroscopic interval.
assert det*(R/extent)**comb(N,2)>1
# Centered binomials supply the sharpness controls, including odd X.
for L in range(8,101):
    m=L//2
    offset=(m*(m+1)+2)//4
    y=[comb(i,2)-m*i+offset for i in range(L+1)]
    assert max(map(abs,y))==(m*(m+1)+3)//4
    assert 4*max(map(abs,y))>=m*(L-m)
    assert y[2]-2*y[1]+y[0]==1
    for p in primes(isqrt(L)):
        assert all((a-b)%p==0 for a,b in zip(y,y[p*p:]))
print('centered quadratic controls',93)
