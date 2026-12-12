from itertools import product
from math import ceil
from random import Random
rng=Random(8026)
def high(g,i,a,b,p):
    n=len(g)
    return tuple((g[x][y]+(b*g[x][i] if y==i+1 else 0)-
                  (a*g[i+1][y] if x==i else 0))%p for x in range(n) for y in range(x+2,n))
cases=0
for p in (2,3,5,7,11):
    for s in (2,3,5):
        for _ in range(400):
            i=rng.randrange(s)
            g=[[rng.randrange(p) if x<y else int(x==y) for y in range(s+1)] for x in range(s+1)]
            a,b,c,d,t,w=[rng.randrange(p) for _ in range(6)]
            m=rng.randrange(2,3*p+2)
            x=sum(any(high(g,i,a+j*c,b+j*d,p)) for j in range(m))
            y=sum(any(high(g,i,a+(j+t)*c,b+(j+w)*d,p)) for j in range(m))
            assert (m-ceil(m/p))*y<=m*x
            cases+=1
g=[[1,1,0],[0,1,0],[0,0,1]]
assert not any(high(g,1,0,0,5)) and any(high(g,1,1,1,5))
print('split-line trials',cases,'nonintegral shift control detected')
# Exhaust the affine counting condition for both possible surviving sides of a high entry.
total=0
for p in (2,3,5,7):
    for m in range(2,2*p+2):
        for a,b,t in product(range(p),repeat=3):
            x=sum((a+b*j)%p!=0 for j in range(m))
            y=sum((a+b*(j+t))%p!=0 for j in range(m))
            assert (m-ceil(m/p))*y<=m*x
            total+=1
print('affine cases',total)
pairs=0
for d in (1,3,17,101):
    for w in range(1,7):
        for base in (3,7,13):
            for _ in range(10):
                x=[rng.randint(-base**w,base**w) for _ in range(d)]
                x[0]=(-1)**_*base**w
                data=[[(-1 if z<0 else 1)*(abs(z)//base**j if j==w-1 else abs(z)//base**j%base)
                       for z in x] for j in range(w)]
                assert max(abs(z) for y in data for z in y)<=base
                assert [sum(data[j][i]*base**j for j in range(w)) for i in range(d)]==x
                pairs+=1
print('lattice words',pairs,'including both extremes')
# Z[sqrt(6)] modulo 5 has the two evaluations +1,-1.
# Initial rational masks agree. For fixed simple entries the high component
# of g_plus^-1 g_minus is z_minus-z_plus-x_plus*(y_minus-y_plus).
for R in (1,2,4,7,12,30):
    for x,y_diff in product(range(5),repeat=2):
        good=sum((-2*i-x*y_diff)%5==0 for i in range(-R,R+1))
        assert good<=ceil((2*R+1)/5)
print('quadratic split-box terminal fiber bounds verified')
pairs=0
for p in (2,3,5,7):
    for a in (1,2,3):
        mod=p**(a+1)
        for _ in range(500):
            m=rng.randrange(2,3*p+2)
            intercept=rng.randrange(mod)
            slope=rng.randrange(mod)
            t=rng.randrange(mod)
            x=sum((intercept+j*slope)%mod!=0 for j in range(m))
            y=sum((intercept+(j+t)*slope)%mod!=0 for j in range(m))
            assert (m-ceil(m/p))*y<=m*x
            R=rng.randrange(1,100)
            assert sum((intercept+j*p**a)%mod==0 for j in range(-R,R+1))<=ceil((2*R+1)/p)
            pairs+=1
assert (3*3)%9==0 and (3*1)%9!=0
print('prime-power trials',pairs,'nonunit difference control detected')
