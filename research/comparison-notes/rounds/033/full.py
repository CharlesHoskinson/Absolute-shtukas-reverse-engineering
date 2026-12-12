"""Assemble the full precision-32 reference and check the multiplication law."""
from odd import *
from random import Random
def build():
 Y,ref=certificate()
 adjust(ref,Y)
 ph=ir.quadratic_phases()
 odd=[solve(i,Y,ref,ph) for i in (1,3)]
 vals,rows,_=run(True)
 masks=(4,4,41088)
 assert all(parity(r&m)==c for r,v in rows for c,m in zip(v,masks))
 P={g:tuple((x+32*parity(z&m))%64 for x,m in zip(v,masks)) for g,(v,z) in vals.items()}
 def elem(g):
    l,m=ph[tuple(x%16 for x in g)][:2]
    return g,chi_two(g),l,m,0,0,0
 def mul(x,y):
    g,t,l,m,n,u,w=x
    h,T,L,M,N,U,W=y
    d=ir.determinant(g)
    a,b,c,e=chars(g)
    return (elliptic_product(g,h,64),(t+d*T)%8,(l+d*L)%32,(m+d*M)%32,(n+d*N)%8,
            (u+U+e*N)%2,(w+W+a*T+c*M+(a+b+e)*N)%2)
 def evaluate(x):
    g,t,l,m,n,u,w=x
    a=tuple(q%32 for q in g)
    _,t0,l0,m0,*_=elem(a)
    X=(t-t0)//2%2
    L=(l-l0)//8%2
    p,q,r=P[a]
    q=(q+32*u)%64
    r=(r+32*(X+w))%64
    y1=(odd[0][a]+l+4*t+16*(L+g[2]//32))%32
    y3=(odd[1][a]+m+4*t+4*n+16*u)%32
    z=(r-p-q-4*y1-4*y3)%64
    assert z%2==0
    y2=(11*(z//2))%32
    V=(p%32,y1,y2,y3,q%32)
    expected=list(Y(a))
    expected[1]+=8*(X+L)
    expected[2]+=8*(t+n)
    expected[3]+=8*(X+(m-m0)//8)+4*n
    assert tuple(x%16 for x in V)==tuple(x%16 for x in expected)
    return V,(p,q,r)
 return ref,elem,mul,evaluate

def check():
 assert 160**2-25585==15 and 6**2+714==30*25 and 1+1==2
 ref,elem,mul,E=build()
 rng=Random(33)
 def change(x):
    g,t,l,m,n,u,w=x
    return tuple(a+32*rng.randrange(2) for a in g),t+2*rng.randrange(4),l+8*rng.randrange(4),m+8*rng.randrange(4),rng.randrange(8),rng.randrange(2),rng.randrange(2)
 def test(x,y,D):
    V,P=E(x);W,Q=E(y);Z,R=E(mul(x,y))
    a=[dot(r,W)-w for r,w in zip(D,W)]
    assert all((v+w+d-z)%32==0 for v,w,d,z in zip(V,W,a,Z)),(x,y,V,W,Z,a)
    assert all((p+q+dot(r,a)-z)%64==0 for p,q,r,z in zip(P,Q,PROJECTIONS,R))
 gens=list(map(elem,GEN))
 keys=list(ref)
 kgens=[(ONE,*v) for v in [(2,0,0,0,0,0),(0,8,0,0,0,0),(0,0,8,0,0,0),(0,0,0,1,0,0),(0,0,0,0,1,0),(0,0,0,0,0,1)]]
 kgens.extend((tuple(a+32*int(i==j) for i,a in enumerate(ONE)),0,0,0,0,0,0) for j in range(4))
 for g in keys:
    D=dual(g,64)
    x=elem(g)
    for y in gens+kgens:test(x,y,D)
    test(change(x),change(elem(rng.choice(keys))),D)
 print('direct tests',len(keys)*5,'section edges,',len(keys)*10,'kernel edges and',len(keys),'perturbed products')
 t=(ONE,0,0,0,1,0,0)
 for j in (0,4):
    g=gens[j]
    a,A=E(mul(g,t));b,B=E(mul(t,g))
    diff=tuple((x-y)%32 for x,y in zip(a,b))
    proj=tuple((x-y)%64 for x,y in zip(A,B))
    print('commutator',j,diff,proj)
    z=mul(g,t)
    for i in [4,5]:
        bad=list(z)
        bad[i]^=1
        assert E(bad)[0]!=a
    assert (diff,proj)=={0:((0,0,16,0,0),(0,0,32)),4:((0,0,0,16,0),(0,32,32))}[j]
if __name__=='__main__':check()
