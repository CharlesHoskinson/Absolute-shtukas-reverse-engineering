from math import gcd
from sympy import factorint,Poly,symbols,discriminant
from fractions import Fraction
X=symbols('X')
a=13
for k in range(2,10):
    q=(1-k)**(k-1)
    r=k**k
    for u in range(1,10000):
        b=u*a
        c=q*a**k-r*b
        if u%a==0 or gcd(c*b,2*3*k*(k-1))!=1:continue
        if all(e==1 for e in factorint(abs(c)).values()):break
    else:raise AssertionError(k)
    G=Poly(X**(k-1)*(X+a)-b,X)
    assert G.is_irreducible and abs(G.discriminant())==abs(b**(k-2)*c)
    h=Poly((X-(k-1)*a)**(k-1)*(X+a)-r*b,X)
    assert h.nth(1)==0 and h.nth(0)==c
    print('k b c',k,b,c)
for l in (3,7,11,19,23,31):
    norm2=Fraction(l+1,4*l)
    assert 4*norm2==1+Fraction(1,l) and l%4==3
print('quadratic scalar equality verified')
