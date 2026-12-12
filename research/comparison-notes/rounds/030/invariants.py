from rank import *
def row(p,i,r,s):
    v=[1,i,r,r*i,s,s*i,r*s,r*s*i]
    vals=[sum(x.numerator*pow(x.denominator,-1,p)*y for x,y in zip(a,v))%p for a in A]
    assert all(vals)
    return sum(int(pow(x,(p-1)//2,p)!=1)<<j for j,x in enumerate(vals))
piv={}
for line in Path(__file__).with_name('rank.txt').read_text().splitlines():
    _,p,_,i,r,s,_,mask=line.split()
    p,i,r,s=map(int,(p,i,r,s))
    a=row(p,i,r,s)
    assert a==int(mask,16)
    for j in range(3):
        signs=[i,r,s]
        signs[j]*=-1
        b=a^row(p,*signs)
        while b:
            k=b.bit_length()-1
            if k not in piv:
                piv[k]=b
                print('prime',p,'roots',i,r,s,'flip',j,'difference',hex(b))
                break
            b^=piv[k]
print('necessary rank',len(piv),'dimension at most',21-len(piv))
# Quotient by the restrictions of rational characters. Their span need
# not be contained in the 21 classes to apply this test.
rows=[]
for line in Path(__file__).with_name('rank.txt').read_text().splitlines():
    _,p,_,i,r,s,_,mask=line.split()
    p=int(p)
    rows.append(int(mask,16)|(sum(int(pow(x,(p-1)//2,p)!=1)<<j for j,x in enumerate([2,5,17,43]))<<21))
def solve(rows):
    piv={}
    for b in rows:
        while b:
            k=b.bit_length()-1
            if k not in piv:piv[k]=b;break
            b^=piv[k]
    return len(piv)
print('rational image rank on rows',solve([x>>21 for x in rows]))
print('combined rank',solve(rows+list(piv.values())))
