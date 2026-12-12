from itertools import product
from math import prod
from sympy import primerange
def sq(a,p):
 while a%(p*p)==0:a//=p*p
 if p==2:return a%8==1
 return pow(a,(p-1)//2,p)==1
def inK(a,p):
 return any(sq(x,p) for x in (a,1290*a))
def poss(primes,signs):
 return [a for a in [prod(i**j for i,j in zip([2,3,5,43],t)) for t in product(range(2),repeat=4)] if all(inK(a,p) or (signs and inK(-a,p)) for p in primes)]
S=[2,3,5,7,17,43]
print('square',poss(S,False),'signed',poss(S,True))
for p in primerange(47,10000):
 if p%4!=1 or sq(15,p) or not sq(1290,p):continue
 rs=[r for r in range(p) if (215*r*r-96)%p==0]
 ys=[(1+r)*pow((12-5*r)*pow(12+5*r,-1,p),10,p)*pow(5,-20,p)%p for r in rs]
 if all(pow(y,(p-1)//4,p)==1 for y in ys):
    assert p==89 and poss(S+[p],True)==[1,1290] and poss(S,True)==[1,15,86,1290]
    print('auxiliary',p,rs,ys,poss(S+[p],True))
    break
else:raise AssertionError("auxiliary prime not found")
