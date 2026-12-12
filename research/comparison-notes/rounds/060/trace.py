"""Check finite coefficients and local depth tests in the IR39 application."""
from math import comb
from pathlib import Path
from hashlib import sha256
import re
note=Path('brox/fc6a4e52/checkpoints/CP-IR39-prismatic-trace.md').read_text()
pins=re.findall(r'`([0-9a-f]{64})`',note)
assert len(pins)==2
for key,pin in zip(('akn-relative','akn-truncated'),pins):
    f=Path('supplement')/(key+'.pdf')
    assert sha256(f.read_bytes()).hexdigest()==pin
    print(key,pin)
rows=[]
for d in [1,2,5]:
    for l in range(1,8):
        v=d*l
        for j in range(1,5):
            if v<j+1 or not comb(4,j)*(2*l)**(4-j)*4**j%5:continue
            if 4*v+5*(4-j)>25:continue
            if j==4 and (v==6 or (d==1 and l==5)):continue
            rows.append((v,l,j))
assert sorted(rows)==[(2,1,1),(2,2,1),(3,3,2),(4,2,3),(4,4,3),(5,1,3),(5,1,4)]
for v,l,j in sorted(rows):
    c=comb(4,j)*(2*l)**(4-j)*4**j%5
    assert c
    for sign in (1,-1):
        for k in range(5):
            assert sign**4==1 and (4*k)**j*comb(4,j)*(2*l)**(4-j)%5==c*k**j%5
    print('weight',j+1,'multiplier',c)
    if j==4:continue
    for m in range(1,5):
        s=[sum(k**j*comb(k*m,a) for k in range(5))%5 for a in range(5-j)]
        assert s[:-1]==[0]*(4-j) and s[-1]!=0
    d=4*v+5*(4-j)
    assert (d<25 and d%5) or (d==25 and j==3)
    eig=pow(2,-j,5)
    assert eig not in (1,2) if j<3 else eig==2
    assert all((2*k%5)**j*eig%5==k**j%5 for k in range(5))
    print('integer depth',d,'eigenvalue',eig)
for c in range(1,5):
    assert len({i*c%5 for i in range(5)})==5
    assert all((t**5-t-c)%5 for t in range(5))
    assert all((c*k)%5 for k in range(1,5))
assert all(k**4%5==1 for k in range(1,5))
print('Four nonzero Artin-Schreier constants, all Frobenius orbits length five')
