from root import *
x8,y8,L,sm=data()
X0=X(i,r,c,d,two)
X1=X(-i,r,r/c,-i*d,-two)

Y=(1+1/c+c*c/r+c/r+d*(2+c)/r+d/c)/2
Yalt=two*(1+r+s+c*(1+r-s)+d*(r-1-s))/(8*r*r)
assert Y*Y==X0*X1*x8/c
assert Yalt*Yalt==X0*X1*sm*(x8-1)/(two*L)
assert ((1+s+r)/(two*c))**2==1+r
