from quartic import *
from math import gcd
# Scalar local coordinates are in powers of t and H, in sixteenths.
tames={5:F(215,1536),7:F(119,3440),17:F(119,3440),43:F(215,1536)}
def val(a,p):
    j=0
    while a.numerator%p==0:a/=p;j+=1
    while a.denominator%p==0:a*=p;j-=1
    return j,a
def factors_of(n):return [i for i in range(2,n+1) if n%i==0 and all(i%j for j in range(2,int(i**.5)+1))]
def field(p):
    d=4 if p%4==1 else 2
    n=p**d-1
    g=next(x for x in range(2,p) if all(pow(x,(p-1)//a,p)!=1 for a in factors_of(p-1)))
    # X^d=g is irreducible for these (p,d).
    def mul(x,y):
        z=[0]*d
        for i,u in enumerate(x):
            for j,v in enumerate(y):z[(i+j)%d]+=u*v*(g if i+j>=d else 1)
        return tuple(b%p for b in z)
    one=(1,)+(0,)*(d-1)
    def power(x,r):
        y=one
        while r:
            if r%2:y=mul(x,y)
            x=mul(x,x);r//=2
        return y
    fac=factors_of(n)
    H=next(x for x in product(range(p),repeat=d) if power(x,n//(p-1))==(g,)+one[1:] and all(power(x,n//a)!=one for a in fac))
    logs={};table=[];x=one
    for i in range(n):logs[x]=i;table.append(x);x=mul(x,H)
    assert len(logs)==n and x==one
    return n,logs,table
def evaluate(p):
    n,logs,table=field(p);d=len(table[0]);N=16*n
    def mono(a):
        j,b=val(F(a),p)
        b/=val(tames[p],p)[1]**j
        z=b.numerator*pow(b.denominator,-1,p)%p
        return 16*j,16*logs[(z,)+(0,)*(d-1)]
    v,L=mono(mu);v//=16;L//=16*(n//(p-1))
    k=v*((p-1)//2)-L
    c=pow(p,v,N)
    def phase(x,y):
        assert x[0]==y[0]
        diff=((x[1]+k*n*x[0])*c-y[1])%N
        assert diff%(N//4)==0
        return diff//(N//4)
    roots=[tuple(t//4 for t in mono(a)) for a in U[1:]]
    chars=[phase(x,x) for x in roots]
    def root(a):
        u=ex(a)
        return tuple(dot(u,r) for r in zip(*roots))
    def single(a):
        s=root(1-a);r=root(a)
        b=phase(s,s);A=phase(r,r)
        ys=[]
        for i in range(4):
            u,e=s;e=(e+i*N//4)%N
            if u>0:t,j=0,0
            elif u<0:t,j=u,e+N//2
            elif e==0:
                t,j=mono(a);j-=mono(4)[1]
                assert t>0
            else:
                assert e%16==0
                z=tuple((int(h==0)-x)%p for h,x in enumerate(table[e//16]))
                t,j=0,16*logs[z]
            assert t%4==j%4==0
            ys.append((t//4,j//4))
        diff=r[1]-sum(y[1] for y in ys)
        assert diff%(N//4)==0 and r[0]==sum(y[0] for y in ys)
        ys[0]=(ys[0][0],ys[0][1]+diff)
        e=[phase(y,ys[(c*i+b)%4]) for i,y in enumerate(ys)]
        assert sum(e)%4==A
        return c*dot(range(4),e)%4
    fs=[single(a) for a,j in terms]
    f=(sum(j*u for (_,j),u in zip(terms,fs))+fix(chars))%4
    # Record all ordered cup primitive values for offsets of mu and 21.
    A=dot(m,chars)%4;b=dot(l,chars)%4
    vals=[3*(f-c*y*A+x*(b+(c-1)*y))%4 for x,y in product(range(4),repeat=2)]
    print('p,F,I,chi,chars,Steinberg,fix,A,B,base',p,v,k,c%4,chars,fs,fix(chars),A,b,3*f%4)
    print('offset table',vals)
    return chars,c%4,fs,vals
def offset_check(p):
    chars,c,fs,tbl=evaluate(p)
    pairs=[(ex(t),ex(1-t),f,j) for (t,j),f in zip(terms,fs)]
    for r in product(range(4),repeat=6):
        new=[(k+(c-1)*x)%4 for k,x in zip(chars,r)]
        f=fix(new)
        for a,b,s,j in pairs:
            f+=j*(s-c*dot(b,r)*dot(a,chars)+dot(a,r)*dot(b,new))
        assert 3*f%4==tbl[4*(dot(m,r)%4)+dot(l,r)%4]
    print(p,'all 4096 offsets checked')
if __name__=='__main__':
    check()
    for p in tames:offset_check(p)
