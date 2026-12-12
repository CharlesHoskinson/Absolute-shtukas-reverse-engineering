from pathlib import Path
from fractions import Fraction
from itertools import product
from math import isqrt
raw=next(x for x in Path(__file__).with_name('basis.txt').read_text().splitlines() if x.startswith('coefficients '))
A=[[Fraction(a) for a in v.split(", ")] for v in raw[len("coefficients [["):-2].split("], [")]
assert len(A)==21 and all(len(v)==8 for v in A)
def rank():
    piv={}
    for p in range(13,20000,4):
        if any(p%d==0 for d in range(2,isqrt(p)+1)):continue
        if any(pow(x,(p-1)//2,p)!=1 for x in (-1,1290,25585)):continue
        if any(x.denominator%p==0 for v in A for x in v):continue
        roots=[next(i for i in range(p) if (i*i-x)%p==0) for x in (-1,1290,25585)]
        for signs in product([1,-1],repeat=3):
            i,r,s=[a*b for a,b in zip(roots,signs)]
            vals=[sum(int(x.numerator)*pow(x.denominator,-1,p)*y for x,y in zip(a,[1,i,r,r*i,s,s*i,r*s,r*s*i]))%p for a in A]
            if not all(vals):continue
            row=sum(int(pow(x,(p-1)//2,p)!=1)<<j for j,x in enumerate(vals))
            orig=row
            while row:
                j=row.bit_length()-1
                if j not in piv:
                    piv[j]=row;print('prime',p,'roots',i,r,s,'mask',hex(orig));break
                row^=piv[j]
            if len(piv)==21:return 21
    return len(piv)
if __name__=='__main__':assert rank()==21
