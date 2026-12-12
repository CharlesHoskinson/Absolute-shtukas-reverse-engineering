"""Exact algebraic controls. No analytic continuation or finiteness theorem is inferred."""
from sympy import symbols,diff,cancel,Poly,Rational
from math import gcd,lcm
x=symbols('x')
def radical(p):return Poly(p,x).sqf_part().monic().as_expr()
for d in [3,5,7,9,11]:
 A=x**d;B=(1-x)**d;C=(A+B).expand();U=x*C
 W=diff(A,x)*B-A*diff(B,x)
 assert cancel(U*diff(A,x)*B+(C-U)*diff(B,x)*A)==0
 assert cancel(A*B*diff(C,x)-(A-U)*W)==0
 assert Poly((U+U-C)*diff(C,x),x).rem(Poly(C,x)).is_zero
 P,Q,R=map(radical,[A,B,C])
 for den,num in [(P*Q,U-A),(P*R,U),(Q*R,C-U)]:
    assert Poly(num,x).rem(Poly(den,x)).is_zero
 assert Poly(U,x).LC()/Poly(A,x).LC()==d
 assert Poly(U+1,x).rem(Poly(P*R,x)).is_zero is False
 print('odd power',d,'exceptional ratio',d,'perturbation rejected')
# A nonbirational replacement x -> x^e creates a common pencil.
for e in [2,3,4,5]:
 P=x**e+1;Q=x**e+2;R=x**e+3
 A=P*R-P*Q;C=P*R+Q*R
 assert cancel(A/C-P/((P+Q)*R))==0
 assert cancel((P*R)/C-P/(P+Q))==0
 assert Poly(P*2-Q,x).as_expr()==x**e
 print('pencil pullback degree',e)
# Distinct fractions with smooth denominators obey the lcm separation.
ds=[2**i*3**j for i in range(8) for j in range(6)]
pairs=0
for u in ds:
 for v in ds:
    if u>=v:continue
    a,b=17*u//23,17*v//23
    if a*v==b*u:continue
    assert abs(a*v-b*u)>=gcd(u,v)
    assert abs(Rational(a,u)-Rational(b,v))>=Rational(1,lcm(u,v))
    pairs+=1
print('lcm checks',pairs)
# Eliminate the square of the half-difference of two Riccati solutions.
g,h,t=symbols('g h t')
D=t*(1-t);f=(g+h)/2;V=(h-g)**2/4
def deriv(z):return Rational(1,2)+(z-t)**2/(2*D)
assert cancel(D*(deriv(g)+deriv(h))-D-(f-t)**2-V)==0
assert cancel(D*(h-g)*(deriv(h)-deriv(g))/2-2*(f-t)*V)==0
print('both differential identities checked')
