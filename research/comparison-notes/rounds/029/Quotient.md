# Explicit primal correction by ordinary Kummer classes

Under [Beta](Beta.md)'s A210 and A43 inputs, every surviving local tuple in (1) has a global representative on a small quotient. The correction uses only eighth roots of the six positive bad primes and eighth roots of unity. The negative unit needs only its fourth root. The original β is still required for the modulus-32 compact trace.

## Formula

Let m_j=P₀^(4−j)P₁^j in the A36 global frame and w=(1,4,2,4,1). Put U=(−1,2,3,5,7,17,43). Take

    c = Σ_{j,u} C_{j,u} w_j m_j κ₈(u)   mod 8.

These are global cocycles. The untwisted w_j m_j are fixed modulo eight since the elliptic action is trivial modulo two. Expanding a fourth power gives invariance modulo eight, and expanding a product of two squares gives invariance modulo four. The Kummer factors supply the twist. All radicals are unramified outside S.

In the local toric-first basis encode Q by summing its bits with weights 2^(5g+j), numbering generators g from zero in A36 local_data order and j from zero in order of increasing top exponent. At infinity use the diagonal frame. Compare 4Q modulo saturated coboundaries as below. The following representatives cover the variants after the necessary A43 tests. Treat the two varying places independently to cover even combinations which might be incompatible globally.

    2       589840
    3       274
    5       716, 856, 920, 524     index i starting at 0
    7       165
    17      5, 21                  index h starting at 0
    43      393
    real    4

Set a=1 if i is 1 or 2, zero otherwise, and b=1 if i is 1 or 3, zero otherwise. The five rows of C are

    0  0      0      6  5−4a  2+2a  4
    0  1      1      1  0     0     1
    1  2      2      0  0     3−2b  0
    0  1      0      0  0     0     0
    0  5−4h   3+4h   2  7     0     0

For the actual local frames use their matching indices. This gives loc c=P+4Q up to reductions of integral local torsion. Thus (s−β)/2+2c globalizes W modulo 16 by [Beta](Beta.md). The alternative z=4c−β works without s. This calculation does not evaluate the remaining compact trace.

## Verification details

At seven take P on the triangular Tate image with shear x and character χ, writing e for the toric basis and f for the top. Use the negative of ((f+xe)^5−f^5)/(10e). This polynomial is integral for x even. The identity x(gh)=x(g)+χ(g)x(h) gives the cocycle identity with the extra twist. Its top valuation is −1. It vanishes on F and at inertia equals −(16/5,8,8,4,1). This accounts for the subtraction at seven.

The A36 frame B₀ diag(1,s') with s' odd gives the same weighted columns as B₀ modulo eight since (s'^j−1)w_j vanishes there. A quadratic splitting sign disappears in degree four. The odd scalar r converting local Kummer values to the global orientation cancels on converting the twist back. Changes of roots contribute coboundaries by invariance of the weighted columns. At real conjugation either sign for the negative unit works modulo coboundaries. For 4Q only the binary frame matters. Changing a β representative by d b changes its local primitive by 2b. Changing the primitive further by a vector invariant modulo 32 changes Q by the reduction of an integral torsion cocycle d v/32 up to sign. Hence the A210 representative choices suffice.

Stack D=(ρ(g)−1)_g in the local frame. The saturated column lattice is exactly the set of generator values of integral rational coboundaries, including ordinary integral coboundaries. Indeed integrality on these generators extends to the closed group by continuity. All compared cocycles factor locally through the A36 cyclotomic and radical images with these generators. Equality on generators therefore suffices. At real conjugation retain only even j. Saturation replaces a column by half an even sum containing it until the columns are independent modulo two. Each replacement enlarges the lattice by index two and preserves its rational span.

For odd places the diagonal F block bounds the denominators by 2^6 from p^(5−j)−1. At two D/2 has independent columns modulo two, checked below, so the bound is two. At infinity it is also two. Thus changing entries by multiples of 2^16 preserves the saturated image modulo eight, as does using the dyadic shear parameter 21 modulo 64. Indeed for any rational input producing integral output, the perturbation is zero modulo eight by these denominator bounds in either direction. The final solve supplies actual torsion corrections by tracking the rational column operations and using the resulting rational vectors as primitives for integral torsion. For a trace one must retain the actual local frames and root coboundaries or adjust the primitives accordingly.

## Reproduction

Run from the project root with NumPy and the dependencies of A36 and CP-A43. The check uses witness column 9, A43 characters −51170 and 42, and the parity constraints at five from [refine.py](refine.py). It returned local counts (1,1,4,1,2,1,1) and verified all eight matrices at all seven places.

```python
import sys;sys.path.insert(0,'rounds/029')
from mask import *
sys.path.insert(0,'brox/ad742051/computations/CP-A43')
from good_chars import alphabeta
def act(p,G,K):
    if p==0:want=[(1,0)]
    elif p==2:want=[tuple(k2(a,g)%2 for a in (-51170,42)) for g in ((-1,0,0),(5,1,0),(1,2,0),(1,0,1))]
    else:want=[tuple(y%2 for y in x) for x in zip(*(kodd(a,p,PLACES[p][0]) for a in (-51170,42)))]
    actual=[alphabeta(g,2*(B[tuple(x%32 for x in g)]+trans(k-eps(g)))[:,9]%32) for g,k in zip(G,K)]
    return want==actual

U=[-1,2,3,5,7,17,43]
B=verify_global()
def sat(A):
 A=A.copy()
 while True:
  for i in range(1,1<<A.shape[1]):
   ids=[j for j in range(A.shape[1]) if (i>>j)&1]
   u=A[:,ids].sum(axis=1)
   if not np.any(u%2):
    A[:,ids[0]]=u//2
    break
  else:return A%8
mats=[];Tors=[];targets=[];choices=[]
for p in (2,3,5,7,17,43,0):
 B0,gs,ks=local_data(p)
 W=sym(B0,8,False)
 D=np.vstack([sym(g,2**16)-np.eye(5,dtype=np.int64) for g in gs])
 if p==2:assert all(np.any((D@np.array([i>>j&1 for j in range(5)]))%4) for i in range(1,32))
 D=sat(D if p else D[:,::2])
 Tors.append(D)
 V=[]
 for a in U:
  if p==2:r=[k2(a,g) for g in ((-1,0,0),(5,1,0),(1,2,0),(1,0,1))]
  elif p==0:r=[int(a<0)]
  else:r=kodd(a,p,PLACES[p][0])
  V+= [np.kron(r,W[:,j]*mult) for j,mult in enumerate([1,4,2,4,1])]
 mats.append(np.stack(V,axis=1)%8)
 out={}
 for G,K,frame,r,o in variants(p,(-1,1)):
  if p==5 and (o[1]%2 or o[2]%2!=1):continue
  if not act(p,G,K):continue
  q=(differences(B,G,K)@W.T%2).ravel()
  target=q*4
  if p==7:target[-5:]-=np.array([0,0,0,4,1])
  if not any(solve_many(D,(target-a)[:,None],8) is not None for a in out.values()):out[tuple(q)]=target
 masks={2:[589840],3:[274],5:[716,856,920,524],7:[165],17:[5,21],43:[393],0:[4]}[p]
 expected=[4*np.array([(m>>i)&1 for i in range(len(D))]) for m in masks]
 if p==7:expected[0][-5:]-=np.array([0,0,0,4,1])
 assert len(expected)==len(out)
 assert all(any(solve_many(D,(target-a)[:,None],8) is not None for a in expected) for target in out.values())
 choices.append(expected)
 print(p,'choices',len(out),'D',D.shape)

for i,j in it.product(range(4),range(2)):
 a=int(i in (1,2));b=int(i in (1,3))
 C=np.array([[0,0,0,6,5-4*a,2+2*a,4],[0,1,1,1,0,0,1],[1,2,2,0,0,3-2*b,0],[0,1,0,0,0,0,0],[0,5-4*j,3+4*j,2,7,0,0]])
 for V,T,c,idx in zip(mats,Tors,choices,[0,0,i,0,j,0,0]):
  diff=(V@C.T.ravel()-c[idx])[:,None]
  coeff=solve_many(T,diff,8)
  assert coeff is not None and not np.any((T@coeff-diff)%8)
print('8 solutions verified')

```
