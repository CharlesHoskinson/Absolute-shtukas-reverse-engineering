from sympy import symbols,discriminant,expand,Poly,factorint,primerange
from math import gcd
X,Y,P,H=symbols("X Y P H")
def sqfree(w):
    return all(e==1 for e in factorint(w).values())
for k in range(2,11):
    q=(1-k)**(k-1)
    r=k**k
    G=Y**(k-1)*(Y+P)-H
    F=(X-(k-1)*P)**(k-1)*(X+P)-r*H
    assert expand(F.subs(X,k*Y+(k-1)*P)-r*G)==0
    assert expand(G.diff(Y)-Y**(k-2)*(k*Y+(k-1)*P))==0
    assert expand(F).coeff(X,1)==0
    assert expand(F.subs(X,0))==q*P**k-r*H
    D=discriminant(G,Y)
    assert expand(D**2-H**(2*k-4)*(q*P**k-r*H)**2)==0
    assert expand(F.subs(X,X+P)).coeff(X,1)!=0
print('degrees 2-10: symbolic substitution, derivative, reciprocal trace, discriminant and shifted negative control')
for k,p,n in [(2,11,3),(3,11,4),(4,13,5),(5,17,6),(6,19,7),(7,23,8),(3,79,4)]:
    ell=23 if p==79 else 1
    q=(1-k)**(k-1)
    r=k**k
    T=p**n
    L=q*q*p**k+r*r*p**(2*n-k)
    v=q*r
    for b in range((2*T+ell)%(ell**2) if ell>1 else 1,T+1,ell**2):
        U=L+v*b
        if not b%2 or gcd(U,p*L*(L**2-4*v*v*T*T))!=1:continue
        if all(sqfree(w) for w in (2*T-b,2*T+b,U)):break
    else:raise ValueError((k,p))
    A=4*T*T-b*b
    assert gcd(U,2*p*b*A)==1 and U>1
    assert (2*q*p**k+r*b)**2+r*r*A==4*p**k*U
    y=Y**(k-1)*(Y+p)
    assert Poly(y*y+b*y+T*T,Y).is_irreducible
    if ell>1:
        assert A%ell==0 and A%(ell*ell)
        assert pow(p,11,23)==22 and all(pow(j,11,23)==1 for j in (1,2,3))
    correction=k-1-gcd(2*n-k,k-1)
    if k%2:assert correction%2
    print('k p n b U marked exponent',k,p,n,b,U,correction)
for k in range(2,11):
    Hx=Poly((X-(k-1)*P)**(k-1)*(X+P)-k**k*H,X)
    # Compute trace by multiplying in the quotient basis using the inverse of X.
    invx=-(Hx.as_expr()-Hx.nth(0)).expand().cancel()/X/Hx.nth(0)
    for w,t in [(1,0),((X-(k-1)*P)/k,1)]:
        trace=sum(Poly((X**i*w*invx).cancel(),X,domain='EX').rem(Hx.set_domain('EX')).nth(i) for i in range(k))
        assert (trace-t).cancel()==0
print('quotient multiplication traces: unweighted zero, y-weighted one, degrees 2-10')
