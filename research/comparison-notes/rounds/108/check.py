"""Project the actual additive generators, pi^e=2, residue F2 or F4."""
from check_absolute import cost,extend
from random import Random

def length(rows):
    # Eliminate unit pivots over Z/4, then count the even subgroup over F2.
    piv={}
    even=[]
    for a in rows:
        x=a[:]
        while any(t%2 for t in x):
            k=next(j for j,t in enumerate(x) if t%2)
            if k not in piv:
                piv[k]=[(v*x[k])%4 for v in x]
                break
            x=[(u-x[k]*v)%4 for u,v in zip(x,piv[k])]
        else:even.append(x)
    # The even multiples of pivot rows must also be included.
    even.extend([[2*t%4 for t in a] for a in piv.values()])
    F={}
    for a in even:
        x=sum((t//2)<<j for j,t in enumerate(a))
        while x:
            j=x.bit_length()
            if j not in F:
                F[j]=x
                break
            x^=F[j]
    return len(piv)+len(F)

def run(C,e,f):
    m,r=len(C),len(C[0])
    n=e*f
    def mul(x,y):
        a=[0]*n
        for i,v in enumerate(x):
            for j,w in enumerate(y):
                h=i//f+j//f
                s=i%f+j%f
                t=v*w*(1 if h<e else 2)
                pos=(h%e)*f
                if s==2:
                    a[pos]-=t
                    a[pos+1]-=t
                else:a[pos+s]+=t
        return tuple(t%4 for t in a)
    def sq(x):return mul(x,x)
    def defect(x,i,l):
        out=[]
        for row in C:
            a,b=mul(row[i],x),x
            for _ in range(l):a,b=sq(a),sq(b)
            out.extend((v-w)%4 for v,w in zip(a,mul(row[i],b)))
        return out
    rows=[]
    R=[]
    for i in range(r):
        for j in range(n):
            x=tuple(int(k==j) for k in range(n))
            D=defect(x,i,1)
            J=defect(x,i,2)
            R.append([0]*(n*m)+[2*t%4 for t in D])
            for sign in (1,-1):
                rows.append(D+[(sign*t)%4 for t in J])
    # q^v at the middle contributes (-1)^v, at the bottom 1.
    # V of vertical columns permits arbitrary even middle corrections.
    for j in range(n*m):
        z=[0]*(n*m)
        z[j]=2
        x=tuple(int(k==j%n) for k in range(n))
        bot=[0]*(n*m)
        bot[(j//n)*n:(j//n+1)*n]=[2*t%4 for t in sq(x)]
        rows.append(z+bot)
    # V of graph columns also supplies (0,2D), already recorded in R.
    def drop(L):
        return length(L)-length([x[:n*m]+[2*v%4 if j%n>=n-f else v for j,v in enumerate(x[n*m:])] for x in L])
    g,gt=drop(R),drop(rows+R)
    assert 0<=g<=r*f and g<=gt<=min(m,2*r)*f and g%f==gt%f==0
    def index(j,b):
        return cost(2,3,f-1,e*b,0,extend(C,b,f),j,True)[1]*2**j*e*b
    assert length(R)==index(1,1)*f
    assert length(rows+R)-n*m==index(2,1)*f
    g,t=g//f,(gt-g)//f
    assert g==3*index(1,1)-index(1,3)
    u=3*index(2,1)-index(2,3)-g-t
    assert t<=u<=2*r and g+t+u<=4*r
    return g,t,int(u)

rng=Random(108)
for f in (1,2):
    for e in (1,2,3,4):
        seen=set()
        for m,r in [(3,1),(5,2)]:
            for i in range(5):
                C=[[tuple(rng.randrange(8) for _ in range(e*f)) for _ in range(r)] for _ in range(m)]
                seen.add((r,*run(C,e,f)))
        print('e,f',e,f,'(r,g,t,u)',sorted(seen),flush=True)
C=[[(0,1)],[(0,0)],[(0,0)]]
g,t,u=run(C,2,1)
assert g==1
print('Residual rank zero, positive first gain',g,t,u)
