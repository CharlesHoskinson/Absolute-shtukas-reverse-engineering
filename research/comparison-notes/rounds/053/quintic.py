"""Degree-five double contact at a regular interior shape."""
from sympy import symbols,Poly,diff,factor,cancel
x=symbols('x')
def pair(i,j):
 a=x*j/(i-j)
 return ((1+a)**i*(1-i*a/j)**j).expand()
def check(F,G,low):
 W=diff(F,x)*G-F*diff(G,x)
 assert F.subs(x,0)==G.subs(x,0)==1
 assert not diff(F,x).subs(x,0) and not diff(G,x).subs(x,0)
 assert (diff(F,x,2)*diff(G,x,3)-diff(F,x,3)*diff(G,x,2)).subs(x,0)==0
 if Poly(F,x).gcd(Poly(G,x)).degree():
  print('common root');return
 D=Poly(W,x)
 for J in (F,G):
  J=Poly(J,x)
  D=D.exquo(J.gcd(J.diff()))
 D=D.exquo(Poly(x,x)).monic()
 assert D.degree()==(1 if low else 2)
 # Third member must be divisible by D times its radical.
 T=D*D.sqf_part()
 u=Poly(F,x).rem(T);v=Poly(G,x).rem(T)
 print('extra critical factor',D.as_expr(),'third required',T.as_expr())
 if low:
  c=cancel(Poly(F,x).LC()/Poly(G,x).LC())
  assert not (u-v.mul_ground(c)).is_zero
 else:
  assert any(u.nth(i)*v.nth(j)!=u.nth(j)*v.nth(i) for i in range(T.degree()) for j in range(i))
for i in [1,2]:
 for n,j in [(5,2),(3,1),(4,1)]:
  if n==5 and i==2:continue
  print('partitions',(i,5-i),(j,n-j))
  check(pair(i,5-i),pair(j,n-j),n==5)
