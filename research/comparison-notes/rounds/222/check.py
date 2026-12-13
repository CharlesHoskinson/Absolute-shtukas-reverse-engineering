"""Check the repeated part and the order restriction on actual Pell doublings."""
from math import prod
from pathlib import Path
from runpy import run_path

data=run_path(str(Path(__file__).resolve().parents[1]/'214'/'check.py'))
x,y=data['x'],data['y']
P=data['M']//4
oldP=prod(set(data['fx'])|set(data['fy']))
assert x*y//P==2*84630 and P==oldP*x
assert all((p-1 if p%8 in (1,7) else p+1)%16==0 for p in data['px'])

# Include index 34 since 17 divides the real part at index two.
from sympy import factorint

def rad(m):
    return prod(map(int,factorint(m)))

found=False
x,y=1,0
for n in range(1,18):
    x,y=3*x+4*y,2*x+3*y
    X,Y=2*x*x-1,2*x*y
    q=X//rad(X)
    assert X*Y//(rad(X)*rad(x)*rad(y))==2*(x*y//(rad(x)*rad(y)))*q
    if q>1:
        assert q>=4*((2*n)&-(2*n))-1
        print('Pell index and jump factor:',2*n,q)
        found=True
assert found
