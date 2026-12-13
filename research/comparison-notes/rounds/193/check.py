"""Finite comparisons of ray orders and explicit checks of the nonsplit example."""
from math import isqrt
from pathlib import Path
import subprocess

def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))


# GP can report an error on stderr and still exit successfully.
gp = subprocess.run(
    ['gp', '-q', '-f', '-s', '128M', 'check.gp'],
    cwd=Path(__file__).resolve().parent, capture_output=True, text=True, check=True,
)
if gp.stderr.strip():
    raise RuntimeError(gp.stderr)
rows = [list(map(int, line.split())) for line in gp.stdout.splitlines()]
expected=set()
for p,m,a,s,o,b,v,j in rows:
    level=m-int((p,m)==(3,2))+int(p==2)
    k=min(s-1-int(p==2),m-1-int((p,m)==(3,2)))
    assert o==p**k and b==p**(s-1)
    assert v==a+s-1+k and j>=s-1
    if s>=level and s-1>=k+a:
        assert j==s-1
    expected.update((p,m,r) for r in range(2,level+a+3))
assert expected=={(p,m,s) for p,m,_,s,*_ in rows}
assert {(p,m) for p,m,*_ in rows}=={(p,m) for p in [2,3,5,7,11] for m in range(2,7)}|{(3,7),(3,13),(3,15)}
assert [r for r in rows if r[:2]==[3,7] and r[3]==7]==[[3,7,1,7,729,729,13,7]]
# At first stabilization, deleting the largest factor is still wrong.
assert any(p==2 and m==5 and s==6 and v-j!=a+m-1 for p,m,a,s,o,b,v,j in rows)
d=1195742
assert 3**14-1==4*d and all(d%(i*i) for i in range(2,isqrt(d)+1))
assert prime(461) and (193**2-d)%461==0
a,b=81413,-75
assert a*a-d*b*b==-461**3
assert (a-b*193)%461==0 and (a+b*193)%461!=0
assert a%3 and b%3==0 and b%9!=0
d=558260148630165098
assert prime(79) and (19**2-d)%79==0
assert (3**42-1)==d*14**2
assert (3**21+14*19)%79==46 and pow(46,26,79)==1
assert (-4207815952719536+5631686*19)%79==74 and pow(74,26,79)==55
print('Ray orders, early truncation failures and both principal cubes verified.')
