from check_absolute import cost,extend
from check_filtered import phi,q_power
from fractions import Fraction as Q
from random import Random

def rank(rows):
    piv={}
    for a in rows:
        x=sum((v%2)<<i for i,v in enumerate(a))
        while x:
            i=x.bit_length()
            if i not in piv:
                piv[i]=x
                break
            x^=piv[i]
    return len(piv)

def growth(c,l,j):
    f=phi(l,1)
    r=len(c[0])
    cols=[]
    g=[]
    for a in range(j+1):
        for i in range(r):
            top=[int(i==t) for t in range(r)]
            col=[[v]+[0]*(f-1) for v in top]+[row[i] for row in c]
            for s in range(f):
                vec=[]
                for x in col:
                    v=[0]*f
                    for t,b in enumerate(x):
                        for u,sign in q_power(l,1,t*(2**a)+s):v[u]+=b*sign
                    vec+=v
                cols.append(vec)
        dim=rank(cols)
        assert dim%f==0
        g.append(dim//f-sum(g))
    return g[1:]

def test(c,l,j,e,u,d,direct):
    f=phi(l,1)
    r=len(c[0])
    gs=growth(c,l,j)
    _,x=cost(2,l,1,1,0,c,j,direct)
    _,y=cost(2,l,1,e,u,extend(c,e,f),j,direct)
    B=x*2**j
    H=y*2**j*e
    N=2**j-1
    G=sum(2**(j-a)*g for a,g in enumerate(gs,1))
    C=(e+1)//2
    assert G>=2*B-r*N
    assert H>=B+(C-1)*G-r*(Q(d,2)+C-e)*N
    assert 2*(e*B-H)<=r*d*N
    if sum(gs)==j*r and d<=e:assert 2*(e*B-H)==r*d*N
    return gs,x,y

rng=Random(104)
for l in [3,5]:
    f=phi(l,1)
    unit=lambda i: tuple(int(b==i) for b in range(f))
    for e,u,d in [(2,0,3),(2,1,2),(3,0,2),(4,1,4),(5,0,4),(6,0,11)]:
        for j in (1,2,3,4):
            charts=[[[unit(1)]],[[tuple(2*t for t in unit(1))]],[[unit(1),unit(0)],[unit(0),unit(0)]]]
            for m,r in [(1,2),(2,1),(2,2)]:
                charts.append([[tuple(rng.randrange(4) for _ in range(f)) for _ in range(r)] for _ in range(m)])
            for i,c in enumerate(charts):
                direct=e*f*len(c)*2**j<=64
                g,x,y=test(c,l,j,e,u,d,direct)
                if l==3 and j==3 and i==0: print('quadratic residue orbit',g,'e,u,d',e,u,d,'base',x,'upper',y)
                if l==3 and j==2 and i==1:
                    assert g==[0,0] and x>0
                    if e==3:print('residual descent misses the second digit',g,x,y)
print('Plane bounds verified. Large matrices use IR70 recursion only.')
