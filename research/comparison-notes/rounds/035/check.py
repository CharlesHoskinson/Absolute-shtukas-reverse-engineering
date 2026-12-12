"""Finite checks for the conditional index argument. Run from project root."""
import sys
from itertools import product
from math import prod, isqrt
sys.path.insert(0,'brox/37858588/computations/CP-IR01')
from check_a45 import dual

def sq(n):
    assert n
    return n>0 and isqrt(n)**2==n

def at2(n):
    while n%4==0:
        n//=4
    return n%2==1 and n%8==1

def equiv(a,b,test):
    return len(a)==len(b) and all(test(x*y) for x,y in zip(a,b))

def combine(*rows):
    return tuple(map(prod,zip(*rows)))

# Each CB80 row records residual pair and three pure characters.
c1=(1,-1190,1,10,-119)
c2=(-34,1,15,10,-51)
c4=(-510,1,15,1,-34)
v=combine(c1,c2,c4)
assert equiv(v,(15,-1190,1,1,-714),sq)
assert not equiv(v[:2],(1,1),at2)
assert sq(1290*25585*714)
q=(-1,1290,1290,1,-714)
assert equiv(combine(v,q),(1,1,10,1,1),at2)
assert equiv(combine(c1,(1,1290,1,1,1)),(1,1,1,10,1),at2)
assert not at2(10) and not at2(-1190)
print('Squareclasses verified. Omitting torsion leaves nonzero residual.')
count=0
for a,b,c,d in product(range(1,16,2),range(0,16,2),range(0,16,2),range(1,16,4)):
    D=dual((a,b,c,d),16)
    for j in (0,1):
        H=[(r[4]+j*r[1]-int(i==4)-j*int(i==1))%16 for i,r in enumerate(D)]
        assert tuple(x%4 for x in H)==(0,j*(a-1)%4,0,c%4,0)
        P=(H[0],H[4],sum(x*y for x,y in zip(H,(1,4,6,4,1))))
        assert tuple(x%16 for x in P)==(4*j*c%16,0,4*j*(a-1+b+c)%16)
    count+=1
assert count==2048
print(count,'matrices verified for both torsion corrections')
# Exhaust every even lift of the two triples mod 8, pointwise.
for bit in (0,1):
    for i in (0,4):
        lifts=[H for H in product(range(0,8,2),repeat=5)
               if H[0]==4*bit*(i==0) and H[4]==4*bit*(i==4)
               and sum(x*y for x,y in zip(H,(1,4,6,4,1)))%8==0]
        assert len(lifts)==32 and all(H[2]//2%2==bit for H in lifts)
G={(a,b) for a in range(4) for b in range(8) if (a-b)%2==0}
assert G=={((i+2*j)%4,i) for i in range(8) for j in range(2)}
assert sum(a==0 for a,b in G)==4
assert sum(x%4==y%8==z%4==0 for x,y,z in product(range(8),repeat=3))==4
print('128 pointwise lifts verified. Parity subgroup C8 x C2, projection kernel 4. Index 512/4 = 128.')
