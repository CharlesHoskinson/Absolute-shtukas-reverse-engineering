"""Finite checks of the three-edge reconstruction, including both fallback branches."""
from math import gcd
from collections import Counter

def rad(n):
    n=abs(n)
    assert n
    a=1
    p=2
    while p*p<=n:
        if not n%p:
            a*=p
            while not n%p:
                n//=p
        p+=1
    return a*n

def eff(n):
    return rad(n)*(1 if n%2 else 2 if n%32 else 4)

def verify(v,u,shift,step):
    i,j,k=v[shift:]+v[:shift]
    x,y,z=map(eff,(abs(j-k),abs(k-i),abs(i-j)))
    U,V,W=(j-k)//x,(k-i)//y,(i-j)//z
    assert (u-i)%(y*z)==(u-j)%(x*z)==(u-k)%(x*y)==0
    a,b,c=(u-i)//(y*z),(u-j)//(x*z),(u-k)//(x*y)
    assert a*b*c and U*V*W
    assert (U,V,W)==(y*c-z*b,z*a-x*c,x*b-y*a)
    assert a*U+b*V+c*W==0
    assert x%rad(U)==y%rad(V)==z%rad(W)==0
    p,m=a*U+x*b*c,x*b*c-a*U
    assert p or m
    if p:
        assert p%rad(V)==0
        zz=(V+x*c)//a
        yy=(U+zz*b)//c
    else:
        assert m%rad(W)==0
        yy=(x*b-W)//a
        zz=(yy*c-U)//b
    assert (yy,zz)==(y,z)
    if not p or not m:
        which='plus' if not p else 'minus'
        ex.setdefault(which,(v,u,shift))
        count[which]+=1
    # Even when D is negative the same linear deformation preserves it.
    xx,yy,zz=x+step*a,y+step*b,z+step*c
    assert (xx*c-zz*a,yy*a-xx*b,zz*b-yy*c)==(-V,-W,-U)
    assert (xx-x)%a==0 and gcd(U,V)==1
    count['reconstructions']+=1

def scan(bound):
    d=[0]+[eff(n) for n in range(1,bound+1)]
    for h in range(2,bound+1):
        for l in range(1,h):
            r=h-l
            if h*l*r%16 or gcd(l,h)>1:
                continue
            count['eligible']+=1
            A,B,C=d[l],d[r],d[h]
            M=A*B*C
            u0=A*C*(pow(A*C,-1,B)*h%B)
            assert u0%(A*C)==(h-u0)%(B*C)==0 and 0<=u0<M
            assert u0!=l
            if h<=128:
                assert list(range(u0,h+1,M))==[u for u in range(h+1)
                    if u%(A*C)==(h-u)%(B*C)==0]
            if u0 in (0,h):
                assert r==1 or l==1
                count['vertex']+=1
            inside=range(u0 or M,h,M)
            if inside:
                count['interior triples']+=1
                count['interior lifts']+=len(inside)
                assert M*M<h**3
            if h<=256 or inside:
                for u in range(u0-2*M,h+2*M,M):
                    if u in (0,h):
                        continue
                    for s in range(3):
                        verify([0,l,h],u,s,-2)
    print('H <=',bound,dict(count))
    print('Zero eliminants',ex)

count=Counter()
ex={}
scan(4096)
assert set(ex)=={'plus','minus'} and count['interior lifts']>=count['interior triples']>0
