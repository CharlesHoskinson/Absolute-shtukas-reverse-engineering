from fractions import Fraction as F
from math import prod
from sympy import factorint
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'brox/628bd329/computations/CP-IR30'))
from check_cubic import model,size_interval
def radical(m):return prod(map(int,factorint(m)))
assert F(8,15)>F(20,39)
for n in [20,30,40]:
 D=3**n;X=3**(n//5);assert X**5==D
 count=sel=checked=0
 for g in range(X+(D-16-X)%32,2*X+1,32):
    if g%3==0:continue
    count+=1
    A,B,C,t,z=model(D,3,g)
    if 4*radical(A)!=A or radical(B)!=B:continue
    sel+=1
    step=F(A*B*radical(C),D*C)
    lo,hi=size_interval(t,z)
    assert lo>0 and 2*hi/3<step
    checked+=1
 print(n,X,count,sel,checked,flush=True)
 assert checked>0
