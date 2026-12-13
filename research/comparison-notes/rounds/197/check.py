"""Certify the complete minimum in the worked example by rational intervals."""
from fractions import Fraction as F
from math import prod
from subprocess import check_output
primes=[5,41,257,20850200316839121831095437962632829261171944856209]
assert check_output(['gp','-q','-f'],input=f'print(apply(isprime,{primes}))\n',text=True).strip()=='[1, 1, 1, 1]'
L,H=3**53,7*2**186
R=H-L
q=625
assert R==q*prod(primes)
N=6*7*prod(primes)
u=L+9*(R//q)
def grid(v):
    return v%(3*56)==0 and (H-v)%(56*prod(primes))==0
assert grid(u) and grid(u+4*N) and not grid(u+2*N)
def log_bounds(x):
    z=(x-1)/(x+1)
    a=2*sum(z**i/i for i in range(1,81,2))
    return a,a+2*z**81/(81*(1-z*z))
a,b=log_bounds(F(2))
c,d=log_bounds(F(3,2))
e,f=log_bounds(F(8,7))
# log(16H/L) = 140 log 2 - log(8/7) - 53 log(3/2)
lo,hi=140*a-f-53*d,140*b-e-53*c
t,y=F(L,H),F(u,H)
bottom,top=(y-t)*lo-1,y*hi/(1-t)**2-1
assert F(86010,10**6)<bottom<top<F(86011,10**6)
assert 4*N*lo/H>2*top
assert 14*N<H
print('0.086010 < full minimum < 0.086011. Unique minimizer u =',u)
print('N < H/14. Half-step fails the grid.')
