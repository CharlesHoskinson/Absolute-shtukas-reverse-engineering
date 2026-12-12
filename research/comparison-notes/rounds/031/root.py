from tower import *
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'030'))
from rank import A
def delta(i,R,S,mask=0x731f):
    base=[1,i,R,i*R,S,i*S,R*S,i*R*S]
    val=K(1)
    for j,row in enumerate(A):
        if mask>>j&1:
            val*=sum(b*K(Q(x.numerator,x.denominator)) for b,x in zip(base,row))
    return val
def alpha(i,r,c,d,two):
    return (1+i*r/c**2+two*d/c)/(1+i)
def X(i,r,c,d,two):
    return alpha(i,r,c,d,two)*(1+1/c)/c
def data():
    x8=1+s+c*d*(1+c+d)
    y8=(c+d+c*d)*(x8-1-s)-s*(1+s)
    assert y8*y8==x8*(x8-1)*(x8-r*r)
    h=x8-1
    L=4*(y8+h*(1-s))
    sm=(c+d+1)/two
    assert sm*sm==h/d
    return x8,y8,L,sm
