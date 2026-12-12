"""Direct tangent and vertical line check over residue power series."""
from local49 import *
from functools import lru_cache
def direct(t,second,limit):
 o=t.hh**(t.N//8)
 assert o**32==-1
 def sub(x,y):
    return {k:x.get(k,0)-y.get(k,0) for k in x.keys()|y.keys()}
 def mul(x,y):
    out={}
    for k,u in x.items():
        for j,v in y.items():
            if j+k<=limit:out[k+j]=out.get(k+j,0)+u*v
    return out
 def lead(x):
    k=min(k for k,v in x.items() if v!=0)
    return Q(k,32),Q(t.ll[x[k]**t.proj],8)
 @lru_cache(None)
 def series(a,c,d):
    # D^d X, D = w d/dw. The additive constant cancels.
    out={}
    for sign in [1,-1]:
        w=o**((a*sign)%64)
        for v in range((sign*c-1)%64+1,limit+1,64):
            for l in range(1,limit//v+1):
                out[v*l]=out.get(v*l,0)+l*(sign*l)**d*w**l
    if c%64==0:
        w=o**(a%64)
        out[0]=[w/(1-w)**2,w*(1+w)/(1-w)**3,w*(1+4*w+w*w)/(1-w)**4][d]
    return out
 def sc(n,A):return tuple(n*x%64 for x in A)
 times=t.prodall;pw=t.powm;div=t.quot
 def f(A,B):
    v=t.unit(0)
    for j in range(3):
        v=pw(v,2)
        x=sub(series(*B,0),series(*A,0))
        C=sc(2,A)
        if C==(0,0):return times(v,lead(x))
        y=sub(series(*B,1),series(*A,1))
        line=sub(mul(y,series(*A,1)),mul(x,series(*A,2)))
        vertical=sub(series(*B,0),series(*C,0))
        v=div(times(v,lead(line)),times(t.mono(2),lead(series(*A,1)),lead(vertical)))
        A=C
    return v
 def J(A,B):return div(f(A,B),f(B,A))
 a,b,c,d=h.PLACES[t.p][1]
 X=(a+2*second*b,c+2*second*d);Y=(b,d)
 P=sc(8,X);R=sc(8,Y);V=tuple(u+v for u,v in zip(P,R))
 x,y,z,w=J(R,X),J(V,X),J(P,Y),J(V,Y)
 return [pw(x,-1),div(z,w),div(y,x),z]
if __name__=='__main__':
 for place,_ in L:
    p,j=map(int,place.split())
    t=h.Place(p)
    exact=miller(t,j)
    for limit in [96,160]:
        result=direct(t,j,limit)
        scale=t.mono(4) if t.e==1 else (Q(-1),t.mono(Q(-1,4))[1])
        for n,(x,y) in enumerate(zip(exact,result)):
            if n in [0,3]:
                assert t.eq(t.powm(x,2),t.prod(t.powm(y,2),t.powm(scale,1 if n else -1))),(place,n,x,y)
            else:assert t.eq(x,y),(place,n,x,y)
    print(place,'four comparisons agree at both cutoffs')
