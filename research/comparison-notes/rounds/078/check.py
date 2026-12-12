from itertools import product
from math import prod, lcm

# Each column is a two-bit vector. Rank two iff two nonzero vectors differ.
def rank(cols):
    return min(2,len(set(cols)-{0}))
def image(M,x):
    return (M[0] if x&1 else 0) ^ (M[1] if x&2 else 0)
def apply(M,x):
    return image(M,x) ^ (M[2] if x&4 else 0)
maps=list(product(range(4),repeat=3))
dec=list(product(range(4),repeat=2))
hist=[0]*3
for S,T in product(maps,repeat=2):
    forced=rank([apply(T,x) for x in range(8) if not apply(S,x)])
    best=min(rank([t^image(D,s) for s,t in zip(S,T)]) for D in dec)
    stack=len({(apply(S,x),apply(T,x)) for x in range(8)}).bit_length()-1
    assert forced==best==stack-rank(S)
    hist[best]+=1
assert hist[2] and hist[0]
print('F2 decoder, 4096 pairs and 16 choices each, defects 0/1/2',hist)
def mul(x,y):
    a,b=x
    c,d=y
    return ((a*c+2*b*d)%7,(a*d+b*c)%7)
def ev(x,r):
    return (x[0]+r*x[1])%7
vals=list(product(range(7),repeat=2))
assert len({(ev(x,3),ev(x,-3)) for x in vals})==49
for x,y in product(vals,repeat=2):
    for r in (3,-3):
        assert ev(mul(x,y),r)==ev(x,r)*ev(y,r)%7
assert ev((4,1),3)==0 and ev((4,1),-3)!=0
assert ev(mul((0,1),(0,1)),3)!=3*(-3)%7
print('Q(sqrt(2)) split at 7, 2401 products, single-place and mixed-embedding controls')
for ds in product(range(1,9),repeat=4):
    D=prod(ds)
    assert all(D%d==0 for d in ds)
    assert D%lcm(*ds)==0
assert (1-(-1))%3 and abs(1)==abs(-1)
print('4096 finite size alignments, sign control modulo 3')
