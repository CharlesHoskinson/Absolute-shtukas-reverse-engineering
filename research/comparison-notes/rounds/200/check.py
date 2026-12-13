"""Certify the unique minimum and test the square denominator with exact integers."""
from fractions import Fraction as F
from math import gcd
from subprocess import check_output

def log_bounds(x):
    z=(x-1)/(x+1)
    y=2*sum(z**i/i for i in range(1,81,2))
    return y,y+2*z**81/(81*(1-z*z))

def deficit(H,L,u,d):
    a,b=F((H-u)**2,H*(H-L)).as_integer_ratio()
    assert 0<a<b and (b-a)%d==0 and d*(H-L)<2*b*u
    return b

H,L=29*3**74,2**80
R=H-L
p=376314385998586598122922493833021
assert check_output(['gp','-q','-f'],input=f'print(isprime({p}))\n',text=True).strip()=='1'
assert R==5**6*p
u=L+16*(R//625)
M=8*87*5*p
def grid(v):
    return v%(8*87)==0 and (H-v)%(87*5*p)==0
assert grid(u) and grid(u-M) and not grid(u+M//2)
# log(16H/L)=74 log(3/2)+3 log 2+log(29/32)
a,b=log_bounds(F(3,2))
c,d=log_bounds(F(2))
e,f=log_bounds(F(32,29))
lo,hi=74*a+3*c-f,74*b+3*d-e
y,t=F(u,H),F(L,H)
# 0 < g < t and ell <= 4KKc/pi <= ell/(1-t)^2
lower,upper=1-y*hi/(1-t)**2,1-(y-t)*lo
assert F(181173,10**6)<lower<upper<F(181174,10**6)
assert M*lo/H>2*upper
assert gcd(H-u,3**74)==3 and gcd(H-u,5**6)==25
assert deficit(H,L,u,8)==3**72*5**2
print('0.181173 < full minimum < 0.181174 at u =',u)
print('v3(H-u)=1 of 74, v5(H-u)=2 of 6. Reduced denominator 3^72 * 5^2.')
# The exact integer inequality only needs d | L,u and gcd(d,H)=1.
for h in range(3,61):
    for l in range(1,h):
        if gcd(l,h)==1:
            for v in range(l+1,h):
                deficit(h,l,v,gcd(l,v))
# Control for omitting the grid condition on u.
assert (lambda x:(x.denominator-x.numerator)%8!=0)(F((19-13)**2,19*(19-8)))
