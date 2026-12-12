"""Exact finite controls for Round 54. No estimate on primes is inferred."""
from itertools import product
from math import gcd, lcm, prod, comb
from sympy import Matrix, symbols, Poly, primerange, factorint
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ
T=symbols('T')
def rad(n):return prod(factorint(n))
def index(A):
 d=smith_normal_form(A,domain=ZZ)
 return abs(prod(d[i,i] for i in range(A.rows)))
def verify(f):
 L=len(f)-1
 for r in range(1,L//2+2):
  C=Matrix(L-r+1,r+1,lambda i,j:f[i+j])
  v=C.nullspace()
  if v:break
 A=Matrix(r,L-r+2,lambda i,j:f[i+j])
 assert A.rank()==r
 m=A.cols-r
 if not m:return 'square'
 v=v[0]
 v=[int(z*lcm(*(b.q for b in v))) for z in v]
 assert gcd(*v)==1
 B=Matrix(m,A.cols,lambda i,j:v[j-i] if 0<=j-i<=r else 0)
 g=index(A)
 assert A*B.T==Matrix.zeros(r,m) and index(B)==1
 lhs=(A*A.T).det()
 assert lhs==g*g*(B*B.T).det()
 assert lhs!=g*g*((2*B)*(2*B).T).det()
 for p in primerange(2,L+1):
  if p*p>A.cols-1:continue
  if any((a-b)%p for a,b in zip(f,f[p*p:])):continue
  Q=Poly(sum(z*T**i for i,z in enumerate(v)),T,modulus=p)
  order=0
  while not Q.eval(1):
   Q=Q.exquo(Poly(T-1,T,modulus=p))
   order+=1
  assert g%p**max(0,r-min(order,p*p))==0
 return 'padded' if v[-1]==0 or v[0]==0 else 'regular'
from collections import Counter
out=Counter(verify(f) for f in product(range(2),repeat=8) if any(f))
for f in ([0]*4+[1]+[0]*4,[i*i for i in range(19)],[i%4*6 for i in range(25)],[2**i for i in range(16)],[1]+[0]*19+[1]):
 out[verify(f)]+=1
assert out['padded'] and out['regular'] and out['square']
print('Hankel and content controls',sorted(out.items()))
B=(T-1)*(T*T-1)**2*(T**3-1)
for D in range(1,41):
 q,r=divmod(D,4)
 P=Poly(B**q*(T-1)**r,T)
 assert P.degree()<=2*D
 assert sum(P.nth(i)*comb(i,D) for i in range(P.degree()+1))==12**q
 assert sum(abs(z) for z in P.all_coeffs())**2<=(2*D+1)*9**(2*q)*4**r
print('Difference operators',D)
# For each L compute the index also by successive choices at each new node.
for L in range(1,121):
 idx=prod(lcm(*(j//rad(j) for j in range(1,i+1))) for i in range(1,L+1))
 expected=1
 for p in primerange(2,L+1):
  b=p*p
  while b<=L:
   expected*=p**(L+1-b)
   b*=p
 assert idx==expected
print('Full lattice indices',L)
# Exhaustive verification of the lcm discrepancy for one isolated probe.
for M in (4,9,16,25,36,49,64):
 for n in range(2*M+1,100000):
  vals=[k//rad(k) for k in range(n-M,n+1)]
  J=lcm(*vals)
  if J<=n-M:break
 else:raise AssertionError(M)
 assert all(J%v==0 for v in vals)
 assert any((J-1)%v for v in vals)
 print('Sparse example',M,n,J)
for N in range(2,50):
 for k in range(1,200):
  g=gcd(k,3)
  h=(k+g*N-1)//(g*N)
  loss3=k-g*h
  assert k-1==loss3+(g-1)+g*(h-1)
  if k==3:assert loss3==0 and k-1!=loss3
print('Cubic descent controls',48*199)
