"""Cover the closed half interval by dyadic tiles using rigorous Arb enclosures."""
from flint import arb,acb,ctx
from functools import cache
from json import loads
from pathlib import Path
ctx.prec=320
forms=loads(Path(__file__).with_name('forms.json').read_text())
assert len(forms)==15
@cache
def endpoints(n,e):
 if n%2==0:return endpoints(n//2,e-1)
 t=arb(n)*arb(2)**(-e)
 K=acb(t).elliptic_k().real
 w=arb.pi()/(4*K*acb(1-t).elliptic_k().real)
 f=1-acb(t).elliptic_e().real/K+w
 assert 0<w and w<f and f<1
 return t,f,w
def evaluate(g,t,z,d):
 value=slope=arb(0)
 for i,j,k in g:
  value+=k*t**i*z**j
  if i:slope+=i*k*t**(i-1)*z**j
  if j:slope+=j*k*t**i*z**(j-1)*d
 return value,slope
def tile(g,n,e):
 assert e<180, (g,n,e)
 a=endpoints(n,e)
 b=endpoints(n+1,e)
 t,z,w=[l.union(r) for l,r in zip(a,b)]
 d=(1+((z-t)**2+w**2)/(t*(1-t)))/2
 v,s=evaluate(g,t,z,d)
 assert v.is_finite() and s.is_finite()
 if 0 not in v:return (1,0,e)
 if 0 not in s:return (0,1,e)
 i,j,h=tile(g,2*n,e+1)
 k,l,u=tile(g,2*n+1,e+1)
 return i+k,j+l,max(h,u)
for idx,g in enumerate(forms,1):
 blocks=[tile(g,1,e) for e in range(2,129)]
 a,b,c=zip(*blocks)
 print(idx,'nonzero',sum(a),'monotone',sum(b),'max exponent',max(c))
# A deliberately squared midpoint equation must fail both tests at the midpoint.
t,z,w=endpoints(1,1)
v,s=evaluate([(0,2,4),(0,1,-4),(0,0,1)],t,z,2*(w*w+arb(1)/4))
assert 0 in v and 0 in s
print('Squared midpoint rejected')
