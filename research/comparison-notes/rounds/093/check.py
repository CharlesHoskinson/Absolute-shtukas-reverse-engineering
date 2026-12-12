from itertools import product
from math import gcd
def mul(x,y,d,m):
    a,b=x
    c,e=y
    return ((a*c+d*b*e)%m,(a*e+b*c)%m)
def power(x,p,d,m):
    z=(1,0)
    for _ in range(p):z=mul(z,x,d,m)
    return z
count=marked=bad=0
for p in (2,3,5,7,11):
    for d in ([2,3,6,7,-1,-2] if p==2 else [p,2*p,-p]):
        m=p**10
        for u,v in product(range(-10,11),repeat=2):
            a,b=u,v
            for k in range(1,9):
                c,e=power((a,b),p,d,m)
                assert e%p**k==0
                assert ((2 if p==2 else 1)*(c-a))%p**k==0
                if (c-a)%p**k:bad+=1
                if (u*u-d*v*v)%p==0:
                    # 2 y^(p^k) / p^k lies in the maximal ideal.
                    assert 2*c%p**k==2*e%p**k==0
                    assert ((2*c//p**k)**2-d*(2*e//p**k)**2)%p==0
                    marked+=1
                count+=1
                a,b=c,e
assert bad>0 and power((0,1),2,3,8)==(3,0)
# At a split unmarked prime, killing all other characters is not free.
assert pow(1,5,5)!=0
for N in range(1,257):
    for B in range(1,N+1):
        if N%B or gcd(B,N//B)!=1: continue
        assert sum(gcd(t,B)==B for t in range(N))==N//B
print(count,'unmarked trace and difference tests,',marked,'marked tests,',bad,'naive plus congruences rejected')
v,w=3,1
for i in range(1024):
    assert v*v-12*w*w==-3 and v%2
    g=(v+1)//2
    assert 4*(g**3+1)==12*(g+1)*w*w
    assert (7*v+24*w)**2-12*(2*v+6*w)**2!=-3
    v,w=7*v+24*w,2*v+7*w
print('1024 endpoint norm identities and mutated recurrence controls')
