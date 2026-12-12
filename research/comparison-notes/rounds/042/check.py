"""Local Smith data, strict residual mask and scalar readout checks."""
from pathlib import Path
from itertools import product
import sys
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'rounds/034'),str(root/'rounds/027')]
from local import matrix,diagonalize
from residual import dy
N=2**20
for p,want in [(3,[2]*5),(5,[2,2,4,4,4]),(7,[2]*5),(17,[2,2,4,8,16]),(43,[2]*5)]:
    for s in (1,3):
        _,A=matrix(p,s,N)
        ds=diagonalize(A,N)[1]
        assert sorted(ds)==want,(p,ds)
    print(p,want)
assert (-1190)*1290==(-15351)*100 and (-34)*(-510)==15*34**2
assert -903*17==-15351 and dy(-15)==dy(-15351)==0
print('corrected residual (-15,-15351), strict mask',1^4^8)
f=17**5-1
assert f%32==16
for n in range(1,10):
    m=2**n
    values=[v for v in range(m) if f*v%m==0]
    assert len(values)==min(m,16)
    assert all(((f//2*v)%m!=0)==(f*v//m%2==1) for v in values)
    if n==7:
        assert all((v%16==8)==(f//2*v%m==64) for v in values)
        print('17 admissible toric inertia residues at 128',values)
for z,w,t,a,c,h in product(range(4),repeat=6):
    X=w-2*a*h
    R=z-t*X-2*c*h
    assert R%2 == (z+t*w)%2
    for d in (z,w):
        for q in range(2):
            assert [b for b in (0,1) if (64*d+128*q+64*b)%128==0]==[d%2]
    assert [q for q in (0,1) if (256*t+256*q)%512==0]==[t%2]
    assert all((256*t+256*q)%256==0 for q in (0,1))
print('4096 scalar assignments and lower-precision controls checked')
