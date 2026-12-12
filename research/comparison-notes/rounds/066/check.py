from itertools import product
from math import gcd,prod
count=0
for m,q in [(5,11),(25,101),(125,251),(625,11251)]:
    assert all(q%j for j in range(2,int(q**0.5)+1))
    z=next(j for j in range(2,q) if pow(j,m,q)==1 and pow(j,m//5,q)!=1)
    for y in range(1,7):
        a=pow(y,m,q)
        roots=[y*pow(z,i,q)%q for i in range(m)]
        for k,c in product([1,2,3,5,10,25,50,m,m+1],range(1,6)):
            g=gcd(k,m)
            u=prod((1+c*pow(x,k,q))%q for x in roots)%q
            v=prod((1+c*pow(-x,k,q))%q for x in roots)%q
            assert u==pow(1+pow(c,m//g,q)*pow(a,k//g,q),g,q)
            if k%2==0:assert u==v
            else:assert u*v%q==prod((1-c*c*pow(x*x,k,q))%q for x in roots)%q
            if k==2:assert u*v%q==pow(1+pow(c,m,q)*a*a,2,q)
            count+=1
print(count,'direct paired products through M=625')
for d in range(1,31):
    for k in range(1,501):
        g=gcd(k,5**6)
        j=0
        while 5**j<g:j+=1
        l=k//g
        assert d*l+j>=d+2 or (j,l) in [(0,1),(1,1)] or (d,j,l)==(1,0,2)
        assert 4*d>=2*d+2
print('15000 depth cases including contact one and k divisible by five')
# Independent finite quotient of the filtered polynomial ring.
# Weights in twentieths. Keep through weight 25. Three linear generators
# R,S,L have weights 4,4,5. Reduce by R^5=5, S^5=5-5S, L^5=-5L.
def add(a,b):
    out=a.copy()
    for t,v in b.items():
        w=4*(t[0]+t[1])+5*t[2]
        if w<=25:out[t]=(out.get(t,0)+v)%(25 if w<=5 else 5)
    return {t:v for t,v in out.items() if v}
def mul(a,b):
    out={}
    for x,u in a.items():
        for y,v in b.items():
            t=tuple(i+j for i,j in zip(x,y))
            if max(t)<5:out=add(out,{t:u*v})
            else:
                i=t.index(max(t))
                z=list(t);z[i]-=5
                if i!=2:out=add(out,{tuple(z):5*u*v})
                if i!=0:
                    z[i]+=1
                    out=add(out,{tuple(z):-5*u*v})
    return out
def fifth(a):
    b=mul(a,a)
    return mul(mul(b,b),a)
o,r,s,l=(0,0,0),(1,0,0),(0,1,0),(0,0,1)
for a,b,c,t in product(range(5),repeat=4):
    x={o:a,r:b,s:c,l:t,(2,0,0):1,(0,1,1):2}
    assert fifth(x)==add({},{o:a**5+5*b**5+5*c**5,r:5*a**4*b,s:5*(a**4*c-c**5),l:5*(a**4*t-t**5)})
assert fifth({o:1,s:1,r:-1})==add({},{o:1,r:-5})
assert fifth({o:1,s:1})!=add({},{o:1,r:-5})
print('625 truncated fifth powers, radical cancellation and missing-radical control')
