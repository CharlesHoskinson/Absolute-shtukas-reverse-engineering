"""Small exact checks of the arithmetic used before the exponent lemma."""
from collections import defaultdict
from itertools import permutations
from math import gcd,prod
from functools import cache

@cache
def blocks(n):
    base=[1]*5
    v=1
    for p in range(2,n+1):
        if n==1:break
        e=0
        while n%p==0:
            n//=p
            e+=1
        if e:
            base[min(5,e)-1]*=p
            if e>=5:v*=p**e
    return tuple(base),v

def edge(n):
    a=prod(blocks(n)[0])
    return a if n%2 else a*(2 if n%32 else 4)

def grid():
    hits=0
    for H in range(3,560):
        for L in range(1,H):
            R=H-L
            if gcd(L,H)!=1 or L*R*H%16:continue
            x,y,z=edge(R),edge(H),edge(L)
            u=y*z*((H//y)*pow(z,-1,x)%x)
            if not 0<u<H:continue
            hits+=1
            assert u!=L and (u-L)%(x*z)==(u-H)%(x*y)==0
            a,b,c=u//(y*z),(u-L)//(x*z),(u-H)//(x*y)
            U,V,W=y*c-z*b,z*a-x*c,x*b-y*a
            assert (x*U,y*V,z*W)==(-R,H,-L)
            P,T=a*U+x*b*c,x*b*c-a*U
            if P:
                assert P%prod(blocks(abs(V))[0])==0 and (V+x*c)//a==z
            else:
                assert T and T%prod(blocks(abs(W))[0])==0 and (x*b-W)//a==y
    assert hits

def spacing():
    groups=defaultdict(list)
    for H in range(65,129):
        for L in range(1,H):
            if gcd(L,H)>1:continue
            for i,j,k in permutations((L,H-L,H)):
                (I,_),(J,_),(K,v)=map(blocks,(i,j,k))
                assert k==v*prod(K[t]**(t+1) for t in range(4))
                for r in range(1,6):
                    x,y,l=(I[r-1],J[r-1],r) if r<5 else (I[1]*I[3]**2,J[1]*J[3]**2,2)
                    assert gcd(x,y)==1 and i%x**l==j%y**l==0
                    A,B=i//x**l,j//y**l
                    for q in set([K[1]**2,K[2]**3,v,k//K[0]]):
                        residue=x*pow(y,-1,q)%q
                        sign=1 if k==H else -1
                        assert (A*residue**l+sign*B)%q==0
                        key=(A,B,l,q,residue,x.bit_length(),y.bit_length(),k.bit_length(),sign)
                        groups[key].append((x,y,k))
    repeated=False
    for (_,_,_,q,_,_,_,_,_),values in groups.items():
        x,y,k=values[0]
        for X,Y,K in values[1:]:
            cross=abs(x*Y-y*X)
            assert cross%q==0 and (cross or (x,y)==(X,Y))
            assert 128*cross<=16*x*Y*max(k,K)
            repeated|=bool(cross and q>1)
    assert repeated

grid()
spacing()
print('Grid reconstruction, mixed blocks and real and modular spacing checked.')
