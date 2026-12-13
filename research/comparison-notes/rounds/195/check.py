"""Check both signed factors, the trace exceptions and loss at two."""
from math import gcd,prod
from pathlib import Path
from subprocess import run
from sympy import factorint
result=run(['gp','-q','-f','check.gp'],cwd=Path(__file__).resolve().parent,
           capture_output=True,text=True,check=True)
assert not result.stderr.strip(),result.stderr
exceptions=[tuple(map(int,row.split())) for row in result.stdout.splitlines()]
assert [v for v in exceptions if v[0]==3]==[(3,1,1,4,14),(3,3,1,5,110),(3,5,-1,10,970)]
assert (7,2,1,6,198) in exceptions
assert 4**2-2==14 and 5**3-3*5==110 and 10**3-3*10==970

def core(z):
    return prod(p for p,e in factorint(z).items() if e%2)
for p in [2,3,5,7]:
    for m in range(1,33):
        r=m
        fs=[]
        while True:
            fs.append(p**r+1)
            if r%2: break
            r//=2
        fs.append(p**r-1)
        assert prod(fs)==p**(2*m)-1
        for i,x in enumerate(fs):
            for y in fs[:i]:
                assert gcd(x,y) in (1,2)
        cs=[core(x) for x in fs]
        odd=prod(q//gcd(q,2) for q in cs)
        assert core(prod(fs)) in (odd,2*odd)
        if (p,m)==(3,1):
            assert prod(cs)==core(prod(fs))
        if (p,m)==(3,2):
            assert prod(cs)!=core(prod(fs))
print('Signed factorization and cancellation at two checked.')
print('Exceptional traces in the finite ranges (prime, exponent, sign, least trace, given trace)')
for row in exceptions: print(*row)
