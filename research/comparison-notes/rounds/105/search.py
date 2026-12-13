from check_absolute import cost,extend
from fractions import Fraction as Q
from itertools import product
for e in range(2,7):
 for j in [2,3,4]:
    best=0
    for x in product(range(2),repeat=e-1):
        c=[[(0,)+x]]
        a=cost(2,3,0,e,0,c,j,False)[1]
        b=cost(2,3,0,3*e,0,extend(c,3),j,False)[1]
        gain=(a-b)*3*e
        if gain>best:best=gain; ex=(x,a,b)
    print(e,j,best,ex if best else '-',flush=True)
