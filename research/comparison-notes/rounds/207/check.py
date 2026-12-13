"""Integer replay for both order distributions and the cyclotomic partition."""
from math import gcd,prod
from fractions import Fraction
from itertools import combinations
from sympy import divisors,totient,factorint,n_order,cyclotomic_poly
from sympy.abc import x

def orders(g,plus):
    return [d for d in divisors(2*g if plus else g) if not plus or g%d]

def check_weights(g,plus):
    w={d:int(totient(d)) for d in orders(g,plus)}
    assert sum(w.values())==g
    odd=[q for q in factorint(g) if q!=2]
    for k in range(len(odd)+1):
        for f in combinations(odd,k):
            b=prod(f)
            assert sum(v for d,v in w.items() if ((2 if plus else 1)*g//d)%b==0)==g//b
    # An omitted set of at most three orders costs at most three times the cap.
    groups=[odd[::2],odd[1::2]]
    if all(groups):
        share=prod(1-prod(Fraction(q-1,q) for q in group) for group in groups)
        chosen=[d for d in w if all(any(((2 if plus else 1)*g//d)%q==0 for q in group) for group in groups)]
        assert sum(w[d] for d in chosen)==g*share
        cap=Fraction(2*g,prod(min(group) for group in groups))
        assert all(w[d]<=cap for d in chosen)
        kept=sorted((w[d] for d in chosen),reverse=True)[3:]
        assert sum(kept)>=g*share-3*cap

def check_blocks(a,b,g,plus):
    n=a**g+(1 if plus else -1)*b**g
    reconstructed=1
    for d in orders(g,plus):
        h=cyclotomic_poly(d,x,polys=True)
        val=sum(int(c)*a**(h.degree()-i)*b**i for i,c in enumerate(h.all_coeffs()))
        reconstructed*=val
        if d<=2:
            continue
        exceptional=1
        for p,e in factorint(val).items():
            order=int(n_order(a*pow(b,-1,p)%p,p))
            if order!=d:
                exceptional*=p**e
                assert d%p==0 and e==1
            else:
                assert p%d==1
                assert (a**d-b**d)%p**e==0 and (a**d-b**d)%p**(e+1)!=0
        assert d%exceptional==0
    assert reconstructed==n

for plus in (False,True):
    for g in list(range(1,181))+[2*3*5*7*11*13*17,3**3*5**2*7*11]:
        check_weights(g,plus)
    for a,b in ((3,1),(5,3),(9,8),(16,15),(25,9)):
        for g in range(1,21):
            check_blocks(a,b,g,plus)
assert sum(int(totient(d)) for d in divisors(30))!=15
assert 2**3+1==3**2 and int(n_order(2,3))==2
print('Both signs verified for exact order weights, joint divisibility and deletion bounds.')
print('Cyclotomic products and exceptional prime costs verified. Controls detect wrong plus orders and the nonprimitive 3 in Phi_6(2).')

for t in range(4,81,4):
    n,m=t*(4*t-1),t*(2*t-1)
    D,j=3**n,5**m
    assert D%16==j%16==1 and D>j
    A,B=(D-j)//2,(D+j)//2
    C=(B**3+A**3)//D
    assert 4*A*B==(3**(4*t-1))**(2*t)-(5**(2*t-1))**(2*t)
    assert 4*C==3*((3**(4*t+1))**(2*t-1)+(5**(2*t))**(2*t-1))
print('The extracted difference and sum for the moving cubic passed.')
