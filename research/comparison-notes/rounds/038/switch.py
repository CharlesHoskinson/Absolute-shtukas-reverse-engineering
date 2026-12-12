"""Change the Steinberg certificate while retaining Round 32 arithmetic."""
import sys
sys.path[:0]=['rounds/032','brox/c1f533ad/computations/CP-IR15']
import second as s
import strict_tensor as ir15
from contextlib import redirect_stdout
from io import StringIO
import numpy as np

def replacement():
    ir15.verify()
    mon=s.ir.rational_vector
    st=[(2*w,mon(t),mon(1-t)) for t,w in ir15.STEINBERG_TERMS]
    diff=(2*np.outer(mon(s.mu),mon(540))-sum(w*np.outer(x,y) for w,x,y in st))%8
    assert not np.any((diff-diff.T)%8) and not np.any(diff.diagonal()%2)
    swaps=[(i,j,int(diff[i,j])//(1+(i==j))) for i in range(9) for j in range(i+1) if diff[i,j]]
    for i,j,w in swaps:
        diff[i,j]-=w
        diff[j,i]-=w
    assert not np.any(diff%8)
    return swaps,(),st

def run():
    with redirect_stdout(StringIO()):
        return [s.contraction(p) for p in (2,3,5,7,17,43)]+[0]
old=run()
s.recipe=replacement
new=run()
print('Round 32',old)
print('IR15 Steinberg terms in Round 32 basis',new)
print('Difference',[(y-x)%128 for x,y in zip(old,new)])
assert old==[64,64,32,96,64,64,0]
assert sum(new)%128==sum(old)%128==0

def raw():
    mon=lambda x:ir15.unit_vector(x)+(0,0)
    st=[(2*w,mon(t),mon(1-t)) for t,w in ir15.STEINBERG_TERMS]
    return [(i,j,2*w) for i,j,w in ir15.X_TERMS],(),st
base=s.Place.basis
def adjust(t,second):
    roots,word,offsets=base(t,second)
    roots[6]=t.prodall(*(t.powm(r,v) for r,v in zip(roots,s.ir.rational_vector(43))))
    assert t.eq(t.powm(roots[6],8),t.mono(43))
    return roots,word,offsets
s.Place.basis=adjust
s.recipe=raw
direct=run()
print('IR15 rational basis with linked 43 root',direct)
print('Difference',[(y-x)%128 for x,y in zip(old,direct)])
assert new==old and direct==[64,64,96,32,0,0,0]
T=np.eye(9,dtype=int)
T[6,:]=s.ir.rational_vector(43)
def quadratic(terms,M):
    C=np.zeros((9,9),dtype=int)
    for i,j,w in terms:
        C[i,j]+=w
    P=M.T@C@M
    return (np.triu(P)+np.triu(P.T,1))%8
D=(quadratic(raw()[0],T)-quadratic(replacement()[0],np.eye(9,dtype=int)))%8
print('Swap polynomial difference mod 8',[(int(i),int(j),int(D[i,j])) for i,j in zip(*np.nonzero(D))])
expected=np.zeros((9,9),dtype=int)
expected[2,2]=4
assert np.array_equal(expected,D)
assert 119*pow(215,-1,8)%8==1 and 119*pow(215,-1,3)%3==1
for p in [5,7,17,43]:
    assert pow(3,(p-1)//2,p)==p-1
print('64 chi_3 on the norm of the argument accounts for all four shifts.')
