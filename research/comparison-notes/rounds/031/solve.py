from good import *
from squares import evaluate
from splitbad import run as bad
rows=run()
assert lin(rows)==(14,0x7310)
rows+=[evaluate(p) for p in (3,7,5)]
rank,sol=lin(rows)
assert rank==17
rational=[]
for n in (2,5,17,43):
    m,v=lin([(row(*u),int(pow(n,(u[0]-1)//2,u[0])!=1)) for u in primes()])
    assert m==21 and all(not ((a&v).bit_count()%2) for a,b in rows)
    rational.append(v)
def span(basis):
    ans=[0]
    for a in basis:ans+=[x^a for x in ans]
    return ans
allsol=sorted(sol^v for v in span(rational))
assert len(set(allsol))==16
print('rank',rank,'sol',hex(sol),'rational',list(map(hex,rational)))
print('solutions',list(map(hex,allsol)))
m5,c5=bad(5);m17,c17=bad(17)
for x in sorted(allsol,key=int.bit_count):
    print('correction',hex(x),'weight',x.bit_count(),'h5,h17',c5^((x&m5).bit_count()%2),c17^((x&m17).bit_count()%2))
