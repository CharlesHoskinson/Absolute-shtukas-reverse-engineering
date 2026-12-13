"""Evaluate F(Yx)-YF(x) on a prime-field basis by ring multiplication."""
from itertools import product
from functools import lru_cache

def rank(rows,p):
    piv={}
    for row in rows:
        for i,x in enumerate(row):
            if not x: continue
            if i not in piv:
                piv[i]=[a*pow(x,-1,p)%p for a in row]
                break
            row[:]=[(a-x*b)%p for a,b in zip(row,piv[i])]
    return len(piv)

def test(p,e,f,r,c,exhaust=False):
    # Coefficients in F_p or its quadratic extension, z² = -1-(p==2)z.
    n=e*f
    zero=(0,)*n
    def unit(i): return tuple(int(i==j) for j in range(n))
    @lru_cache(None)
    def mul(a,b):
        out=[0]*n
        for i,x in enumerate(a):
            if not x: continue
            for j,y in enumerate(b):
                h=(i//f+j//f)*f
                if not y or h>=n: continue
                t=i%f+j%f
                if t<2: out[h+t]+=x*y
                else:
                    out[h]-=x*y
                    if p==2: out[h+1]-=x*y
        return tuple(a%p for a in out)
    @lru_cache(None)
    def F(a):
        v=a
        for _ in range(p-1): v=mul(v,a)
        return v
    @lru_cache(None)
    def discrepancy(a,x):
        return tuple((u-v)%p for u,v in zip(F(mul(a,x)),mul(a,F(x))))
    def loss(Y):
        return rank(([v for y in Y[i:i+c] for v in discrepancy(y,unit(j))]
                     for i in range(0,r*c,c) for j in range(n)),p)
    s=int(f==1)
    q,b=divmod(e-s,p)
    M=q*min(r,p*c)+min(r,b*c)
    if exhaust:
        got={loss(Y) for Y in product(product(range(p),repeat=n),repeat=r*c)}
        assert got==set(range(0,f*M+1,f)),(p,e,f,r,c,got)
    chains=sorted(((list(range(h,e,p)),i) for i in range(c)
                   for h in range(s,s+p)),key=lambda x:-len(x[0]))
    for want in range(M+1):
        Y=[zero]*(r*c)
        left=want
        for col,(chain,i) in enumerate(chains[:r]):
            k=min(left,len(chain))
            if not k: break
            left-=k
            h=chain[-k]
            if not h: y=unit(1)
            else:
                v=list(zero)
                while h<e:
                    v[h*f]=p-1
                    h*=p
                y=tuple(v)
            Y[col*c+i]=y
        assert loss(Y)==f*want,(p,e,f,r,c,want)
    return M

for p,f,e,r,c in product((2,3),(1,2),range(1,9),(1,2,3,5),(1,2)):
    test(p,e,f,r,c,p**(e*f*r*c)<=2048)
assert test(2,4,1,1,1)==2<3
assert test(2,4,1,2,1)==3
assert test(2,3,1,1,1)==1  # allowing a constant pivot would predict two
assert test(2,3,2,1,1)==2
print('Direct graph ranks match every constructed suffix and all enumerated spectra.')
print('Detected the false unrestricted maximum and false constant pivot over F2.')

# Tame transport. Compare ranks after actual substitution pi=z^a to
# dimensions of successive truncations of the source discrepancy space.
from math import gcd
from random import Random
rng=Random(113)
for p,e,r,c in product((2,3,5),range(1,8),(1,3),(1,2)):
    for _ in range(3):
        Y=[[[rng.randrange(p) for _ in range(e)] for _ in range(c)] for _ in range(r)]
        def image(a,n):
            rows=[]
            for col in Y:
                for i in range(0,n,p):
                    row=[0]*(c*n)
                    for j,y in enumerate(col):
                        for l,x in enumerate(y):
                            for m,sign in [(a*l*p,1),(a*l,-1)]:
                                if m+i<n: row[j*n+m+i]=(row[j*n+m+i]+sign*x)%p
                    rows.append(row)
            return rank(rows,p)
        D=image(1,e)
        for a in (2,3,4,5,7):
            if gcd(p,a)!=1: continue
            weights=[a-(a*h+p-1)//p for h in range(1,min(p,e))]
            drop=a*D-image(a,a*e)
            assert drop==sum(w*(image(1,e-i)-image(1,e-i-1)) for i,w in enumerate(weights))
            assert drop<=sum(sorted(weights*c,reverse=True)[:r])
print('Tame substitutions agree with the weighted filtration formula.')
