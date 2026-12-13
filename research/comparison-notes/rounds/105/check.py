"""Compare the two-ghost projection to descent through ramified substitutions."""
from check_absolute import cost,extend
from random import Random

def mul(x,y,n):
    s=0
    while y:
        if y&1:s^=x
        x<<=1
        y>>=1
    return s% (1<<n)

def evaluate(x,h,n):
    s=0
    for bit in bin(x)[2:]:s=mul(s,h,n)^int(bit)
    return s

def kernel(cols):
    piv={}
    for i,x in enumerate(cols):
        z=1<<i
        while x:
            k=x.bit_length()
            if k not in piv:
                piv[k]=(x,z)
                break
            y,t=piv[k]
            x^=y
            z^=t
        if not x:yield z

def defects(D,n):
    return [sum(((row[i]<< (2*j))%(1<<n))<<(k*n) for k,row in enumerate(D))
            for i in range(len(D[0])) for j in range(n)]

def split(x,s):
    return sum(((x>>i)&1)<<(i//2) for i in range(s,x.bit_length(),2))

def test(C,e,b,h,d):
    n=e*b
    r=len(C[0])
    D=[[x^mul(x,x,e) for x in row] for row in C]
    U=[[evaluate(x,h,n) for x in row] for row in D]
    low=r*e-len(list(kernel(defects(D,e))))
    basis=list(kernel(defects(U,n)))
    high=r*n-len(basis)
    for z in basis:
        for row in D:
            for s in (0,1):
                v=0
                for i,x in enumerate(row):
                    v^=mul(evaluate(split(x,s),h,n),z>>(n*i),n)
                assert (v<<(d//2))%(1<<(b*((e+1-s)//2)))==0
    assert 0<=b*low-high<=r*(d//2)
    return b*low-high,low,high

# For pi=z^b the different exponent is b-1 + be*v_2(b).
rng=Random(105)
for e in range(1,7):
    for b in range(2,7):
        n=b*e
        for m,r in [(1,1),(2,1),(1,2),(2,3)]:
            for i in range(5):
                C=[[rng.randrange(1<<e) for _ in range(r)] for _ in range(m)]
                d=b-1+n*((b&-b).bit_length()-1)
                _,x,y=test(C,e,b,1<<b,d)
                if not i:
                    c=[[tuple((v>>k)&1 for k in range(e)) for v in row] for row in C]
                    assert cost(2,3,0,e,0,c,1,True)[1]*2*e==x
                    assert cost(2,3,0,n,0,extend(c,b),1,True)[1]*2*n==y
                h=(1<<b)|(rng.randrange(1<<n)<<(b+1))
                d=next((k-1 for k in range(1,n+1,2) if h>>k&1),n)
                test(C,e,b,h,d)
for e,b,h,d in [(2,3,8,2),(2,2,12,2)]:
    g,x,y=test([[2]],e,b,h,d)
    assert g==1 and g>d//2-1
    print('Sharp at e,b,H,d =',e,b,bin(h),d,'lengths',x,y,'gain',g)
print('Two-ghost indices and inclusion checked. Random substitutions test the truncated algebra.')
