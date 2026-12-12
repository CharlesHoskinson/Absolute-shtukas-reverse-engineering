"""Integral arithmetic part of the elementary cubic nonvanishing proof."""
from math import gcd,isqrt
def local(a,b,d,m):
    squares={x*x%m for x in range(m)}
    return any((d*r**4+a*r*r*s*s+(b//d)*s**4)%m in squares
               for r in range(m) for s in range(m) if gcd(r,s,m)==1)
for a,b,classes,modulus in [(-39,384,[2,3],9),(78,-15,[-1,3,-3,5,-5,15],128)]:
    for d in classes:
        assert not local(a,b,d,modulus)
        print('excluded',a,b,d,'mod',modulus)
K=2949120
# Coefficients in ascending order. Evaluation at 8 points determines degree <=6.
for x in range(8):
    f=(x*x-384)**2
    g=4*x*(x*x-39*x+384)
    assert (4*x*x-104*x+20)*f+(-x**3-13*x*x+640*x+9984)*g==K
cap=500000
assert cap**3 > 384*K*80000
assert 15*80000>32**4
hits=[]
count=0
for d in (1,6):
    for r in range(1,isqrt(cap//d)+1):
        a=d*r*r
        for s in range(1,isqrt(cap)+1):
            if gcd(a,s)!=1:continue
            count+=1
            b=s*s
            y2=a*(a*a-39*a*b+384*b*b)
            if isqrt(y2)**2==y2:hits.append((a,b,isqrt(y2)))
print('checked',count,'positive candidates, hits',hits)
assert hits==[(16,1,16),(24,1,24)]
for x in (16,24):
    assert (x*x-384)**2==16*4*x*(x*x-39*x+384)
