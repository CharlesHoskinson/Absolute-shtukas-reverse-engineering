"""Check the ray output, the two necessary corrections and the LCM construction."""
from pathlib import Path
import subprocess
from math import lcm,isqrt
from sympy import primerange
def val(n,p):
    assert n>0
    v=0
    while n%p==0:
        n//=p
        v+=1
    return v

# GP can report an error on stderr and still exit successfully.
gp = subprocess.run(
    ['gp', '-q', '-f', '-s', '128M', 'check.gp'],
    cwd=Path(__file__).resolve().parent, capture_output=True, text=True, check=True,
)
if gp.stderr.strip():
    raise RuntimeError(gp.stderr)
rows = [list(map(int, line.split())) for line in gp.stdout.splitlines()]
assert [(p,m) for p,m,*_ in rows]==[(p,m) for p in (2,3,5,7,11) for m in range(2,7)]
for p,m,d,D,h,t in rows:
    n=p**(2*m)-1
    y=isqrt(n//d)
    assert n==d*y*y and D==d*(1 if d%4==1 else 4)
    assert t==val(h,p)+m-1-int((p,m)==(3,2))
    if (p,m)==(3,2):
        assert t!=val(h,p)+m-1
    if (p,m)==(2,4):
        assert t!=m-1
for x in (8,13,33,61,120,500):
    m=lcm(*range(1,x+1))
    for p in (2,3,5,7,11):
        b=1
        for q in primerange(isqrt(x)+1,x+1):
            if q==p or q==2:continue
            assert m%q==0 and m%(q-1)==0 and pow(p,2*m,q*q)==1
            b*=q
        assert m%b==0 and m//b<=x**(isqrt(x)+1)
print("Certified class groups, ray sizes, negative controls and LCM congruences checked.")
