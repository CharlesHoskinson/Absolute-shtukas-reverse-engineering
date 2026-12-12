"""Integer checks, with floating logs only for displayed ratios."""
from functools import lru_cache
from math import gcd, prod, log
from pathlib import Path
from fractions import Fraction as F

@lru_cache(None)
def factors(n):
    f = {}
    p = 2
    while p*p <= n:
        while n%p == 0:
            f[p] = f.get(p, 0)+1
            n //= p
        p += 1 if p==2 else 2
    if n>1:
        f[n]=1
    return f

def effective(n):
    f=factors(n)
    k=f.get(2,0)
    assert not k or k>=4
    return prod(p for p in f if p!=2)*(1 if not k else 4 if k==4 else 8)

def price(L,R,H):
    assert L+R==H and gcd(L,R)==1
    return prod(p**(e+1) for n in (L,R,H) for p,e in factors(n).items() if p>=5)

def val(x,p):
    assert x
    n=abs(x.numerator)
    assert x.denominator%p
    i=0
    while n%p==0:
        n//=p
        i+=1
    return i

def centre(x):
    return 2*(1+x)*(2*x-1)*(x-2)/(1-x+x*x)

for L,R,H,x in [(96,119,215,F(215,96)), (80000,453871,533871,F(80000,533871))]:
    y,z=x**5,1-(1-x)**5
    d=val(x,5)
    assert (val(y,5),val(z,5),val(centre(y)-centre(z),5))==(5*d,d+1,d+1)
    print(L,R,H,factors(L*R*H),price(L,R,H),d+1)

rows=(Path(__file__).resolve().parents[2]/'hodge-grid-4194304.tsv').read_text().splitlines()
by_triple={}
for row in rows[1:]:
    lo,hi,H,L,R,j,D=map(int,row.split())
    assert D*effective(H)==H and 0<j<D and j%effective(L)==(D-j)%effective(R)==0
    P=price(L,R,H)
    assert hi<10**50 or lo>10**50
    by_triple[L,R,H]=(P,hi<10**50 or by_triple.get((L,R,H),(P,False))[1])
    assert P>=1
print(len(rows)-1,len(by_triple),sum(s for P,s in by_triple.values()))
for subset in (False,True):
    pairs=[(log(P)/log(t[2]),t,P) for t,(P,s) in by_triple.items() if s or not subset]
    print('subunit only',subset,'min/max',min(pairs),max(pairs),'counts >= H^i',
          [sum(P>=t[2]**i for _,t,P in pairs) for i in range(1,6)])

for t in (5,23,41):
    k=1<<(8*t*(t+2)).bit_length()
    L,H=t**k,(t+2)**k
    R=H-L
    assert gcd(L,H)==1 and 2*L<H and R%(4*k)==0 and R%3==0 and R%9
    assert 8*t*(t+2)*R < 4*k*H
    assert (R & -R) <= 2*k*(t+1)
