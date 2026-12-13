"""Exact controls for Places.md. Run with Python 3 and SymPy."""
from math import gcd
from sympy import Poly, symbols

X,Y = symbols('X Y')
for k in (3,5,15):
    a,b = (X-Y)/2,(X+Y)/2
    c = Poly(b**k+a**k,X,Y).exquo(Poly(X,X,Y))
    u = Poly(b**k-a**k,X,Y).exquo(Poly(Y,X,Y))
    f = Poly(X*Y*a*b,X,Y)*c*u
    assert f == Poly(a*b*(b**(2*k)-a**(2*k)),X,Y)
    assert f.total_degree()==2*k+2
    for t,z in ((X,Y),(Y,X)):
        h=Poly(f.as_expr().subs(z,1),t)
        assert h.degree()==2*k+1 and h.gcd(h.diff()).degree()==0
        bad=h*Poly(t,t)
        assert bad.gcd(bad.diff()).degree()>0
    # At good primes every zero in either chart has one lift per digit.
    for p in (7,11,13):
        for swap in (False,True):
            def value(z):
                x,y=(1,z) if swap else (z,1)
                return (x-y)*(x+y)*((x+y)**(2*k)-(x-y)**(2*k))
            roots=[z for z in range(p) if value(z)%p==0]
            for e in range(1,4):
                lifted=[]
                for z in roots:
                    children=[z+i*p**e for i in range(p)
                              if value(z+i*p**e)%p**(e+1)==0]
                    assert len(children)==1
                    lifted.extend(children)
                roots=lifted
# At a bad prime a simple rational root need not lift uniquely from mod p.
assert sum(((1+3*i)**6-(1-3*i)**6)%9==0 for i in range(3))==3
for m in range(7,101):
    D,q=81**m,5**m
    r=1+16*((D-1)*pow(16,-1,q)%q)
    j=next(v for v in (r+16*q,r+32*q) if v%3)
    assert 16*q<j<=48*q and j*j<D and gcd(D,j)==1
    assert j%16==D%16==1
    a,b=(D-j)//2,(D+j)//2
    c,u=(b**3+a**3)//D,(b**3-a**3)//j
    assert D*j*a*b*c*u==a*b*(b**6-a**6)
    assert (a*b*c)%q==0 and 240*(q//5)>=j
    assert gcd(j*u,5)==1
    assert (a-8)%5!=0
    small=a//q
    base=D//(16*q)
    assert small==8*(base-(1 if (base-1)%3 else 2))
    assert small*q==a and gcd(small,3)==1
    if m<=10:
        from sympy import factorint
        from math import prod
        def rad(n):
            return prod(factorint(n))
        n=small*b*c
        assert rad(q*n)==rad(5*n)
        assert rad(q*n)//rad(n) in (1,5)
print('Checked the form, both charts, bad reduction, sharpness and floor sequence.')
