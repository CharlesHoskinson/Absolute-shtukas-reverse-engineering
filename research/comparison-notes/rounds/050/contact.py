from sympy import Poly, symbols, diff, cancel, gcd, discriminant
x=symbols('x')
def check(L,R,u,T):
 H=L+R
 deg=lambda z:Poly(z,x).degree()
 n=deg(H)
 W=diff(L,x)*R-L*diff(R,x)
 J=n*H-T*diff(H,x)
 assert cancel(T*(u*diff(L,x)*R+(H-u)*diff(R,x)*L)-n*L*R*H)==0
 assert cancel(L*R*J-T*(u-L)*W)==0
 assert Poly((2*u-H)*J,x).rem(Poly(H,x)).is_zero
 a,b,c=(n-deg(z) for z in (2*L-H,2*u-H,u-L))
 assert deg(W)==2*n-a-1 and deg(J)==n-a-c
 assert a+b+c<=n
 return n,a,b,c
for e in (3,5,7,9,11):
 for k in (1,2,3,4):
    D=(x-2)**k
    L=(D+1)**e;R=(D-1)**e
    u=cancel((D+1)*(L+R)/(2*D))
    assert check(L,R,u,x-2)==(e*k,k,k,k)
    assert check(R,L,L+R-u,x-2)==(e*k,k,k,k)
    try:check(L,R,u+1,x-2)
    except AssertionError:pass
    else:raise AssertionError('perturbed numerator accepted')
 print('exponent',e,'four substitutions and reflections, four perturbations rejected')
assert discriminant(x**3/2-3*x+2,x)==27
print('excluded cubic discriminant 27')
