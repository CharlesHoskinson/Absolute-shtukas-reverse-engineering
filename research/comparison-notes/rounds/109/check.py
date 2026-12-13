"""Compare the proposed bounds to native ghost indices, not just the digit model."""
from fractions import Fraction as Q
from random import Random
from check_absolute import cost,extend,recursion
from check_filtered import phi

def w(a):return Q(1,2**a)-Q(1,4**a)
def cap(j):return Q(2,3)-Q(1,2**j)+Q(1,3*4**j)
def odd(j):return sum(w(a) for a in range(1,j+1,2))

rng=Random(109)
for j in range(1,7):
    assert cap(j)==sum(w(a) for a in range(1,j+1))
    assert odd(j)<Q(2,5)
    for e in [2,3,4,5]:
        for m,r in [(1,1),(2,1),(1,2),(3,2)]:
            C=[[tuple(rng.randrange(-3,5) for _ in range(e)) for _ in range(r)] for _ in range(m)]
            ds=[Q(v,e) for v in recursion(2,e,C,j)]
            assert all(sum(ds[:a])<=min(r,m)*a for a in range(1,j+1))
            low=sum(x/4**a for a,x in enumerate(ds,1))
            high=sum(x/2**a for a,x in enumerate(ds,1))
            actual=cost(2,3,0,e,0,C,j,e*m*4**j<=96)[1]
            assert low<=actual<=high and high-low<=min(m,r)*cap(j)
            if m==r==1:assert high-low<=odd(j)
            if j<=3:
                for b in [2,4]:
                    y=cost(2,3,0,e*b,0,extend(C,b),j,e*b*m*4**j<=96)[1]
                    assert low<=y<=actual
                    d=(b-1)+e*b*(b.bit_length()-1)
                    assert actual-y<=Q(r*d,2*e*b)
    print('depth',j,'general',cap(j),'binary',odd(j),flush=True)

# Inert degree 4 at 2, with a full independent orbit through depth three.
# x is the primitive fifth root, Frobenius conjugates are x,x^2,x^4,x^3.
f=phi(5,1)
for j in (1,2,3):
    for binary in (False,True):
        C=[[(0,1,0,0)]] if binary else [[tuple(int(i==a) for i in range(f))] for a in range(1,4)]
        a=cost(2,5,1,1,0,C,j,j<=2)[1]
        y=cost(2,5,1,2**j,0,extend(C,2**j,f),j,j<=2)[1]
        assert a-y==(odd(j) if binary else cap(j)),(j,a,y)
        print('attained','binary' if binary else 'general',j,a,y,a-y,flush=True)
assert cap(3)>Q(1,2)
