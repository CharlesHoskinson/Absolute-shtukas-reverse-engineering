"""Test every individual flag reduction on interval permutations."""
from itertools import chain
def state(a,t,c):
    d=a+t+c
    n=2*c+3*a+t
    w=list(chain(range(d,d+a),range(c,c+t),range(d+a,n),range(c),range(c+t,d)))
    assert sorted(w)==list(range(n))
    return w

def cut(a,t,c):
    w=state(a,t,c)
    b=a+t
    switched=False
    for i in range(3):
        while w[i]>i+1:
            k=w[i]
            j=k-1
            assert j>i and w.index(j)>i
            double=w[j]>w[k]
            q=w.index(j)
            w[i],w[q]=j,k
            assert (w[j]>w[k])==double
            if i==1 and k==b+2:
                assert double and not switched
                switched=True
            else:
                w[j],w[k]=w[k],w[j]
            assert w[i]==j
        assert w[i]==i+1
    assert switched and w[:4]==[1,2,3,0]
    assert [x-4 for x in w[4:]]==state(a-1,t+1,c-1)

for b in range(1,27):
    for s in [1,2,3,b,2*b,4*b+1]:
        for t in range(b):
            cut(b-t,t,b-t+s)
        assert state(0,b,s)==[(i+s)%(2*s+b) for i in range(2*s+b)]
print('Adjacent moves, unique double-descent choice and residual rotation verified.')

# A cutoff in rank is unnecessary for s=1 with small b, but a large b
# makes the residual alone inadequate even if the starting pair is certified.
assert 7**2>5*1*6 and 27**2<5*11*16
assert (27-4*5,11-2*5)==(7,1)
print('The residual (7,1) cannot certify (27,11) in degree five.')

# Test the corrected sign and the distinction between the two square identities.
from fractions import Fraction
assert Fraction(2772,27*2310)==Fraction(2,45)
assert (30*Fraction(2,45)).denominator!=1
a,x=1,1
b,y=a*a+2*x*x,2*a*x
c,z=b*b+2*y*y,2*b*y
d=c*c+2*z*z
assert d-c==(c-b)*(c+b)+2*(z*z-y*y)==560
assert (c-b)*(c+b)+2*z*z==568
print('Transfer counterexample and missing dyadic term verified.')

# Test the proposed terminal multiset in the specific round 117 move order.
from functools import cache
@cache
def leaves(w,b,s):
    if not w:return b==s==0
    for i,k in enumerate(w):
        if k==i+1:continue
        if k==0:
            if i==4 and b: return leaves(tuple(x-5 for x in w[5:]),b-1,s)
            if i==1 and s: return leaves(tuple(x-2 for x in w[2:]),b,s-1)
            return False
        if i>=4:return False
        j=k-1
        v=list(w)
        v[w.index(j)],v[i]=k,j
        if w[j]>w[k] and leaves(tuple(v),b,s):return True
        v[j],v[k]=v[k],v[j]
        return leaves(tuple(v),b,s)
for n,m in [(12,5),(17,7),(19,8),(22,9)]:
    b=n-2*m
    print('Terminal multiset in prefix order',n,m,leaves(tuple((i+m)%n for i in range(n)),b,m-2*b))
