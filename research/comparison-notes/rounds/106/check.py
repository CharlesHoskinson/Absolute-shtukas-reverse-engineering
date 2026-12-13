"""Pure towers pi^e=2. Compare two simultaneous equations to full q-Witt ghosts."""
from check_absolute import cost
from random import Random

def calc(e,C):
    m,r=len(C),len(C[0])
    def mul(x,y):
        z=[0]*e
        for i,u in enumerate(x):
            for j,v in enumerate(y):
                z[(i+j)%e]+=u*v*(1 if i+j<e else 2)
        return tuple(v%4 for v in z)
    def sq(x):return [mul(t,t) for t in x]
    def times(x):
        return [tuple(sum(a)%4 for a in zip(*(mul(u,v) for u,v in zip(row,x)))) for row in C]
    def sub(a,b):return [tuple((u-v)%4 for u,v in zip(x,y)) for x,y in zip(a,b)]
    def flatten(a):return tuple(t for x in a for t in x)
    def defect(a):return sub(sq(times(a)),times(sq(a)))
    def vec(z):return [tuple((z>>(e*i+j))&1 for j in range(e)) for i in range(r)]
    image={tuple([0]*(e*m))}
    for i in range(e*r):
        col=flatten(defect(vec(1<<i)))
        image|={tuple((x+y)%2 for x,y in zip(col,row)) for row in image}
    ok=bad=0
    rhs=[flatten(sq(defect(vec(z)))) for z in range(1<<(r*e))]
    for z in range(1<<(r*e)):
        a=vec(z)
        h=defect(a)
        if any(t%2 for t in flatten(h)):continue
        u=[tuple(t//2 for t in x) for x in h]
        w=flatten(sub(sq(sq(times(a))),times(sq(sq(a)))))
        if any(t%2 for t in w):continue
        for v in rhs:
            if tuple((i//2+j+k)%2 for i,j,k in zip(w,flatten(sq(u)),v)) in image:ok+=1
            if tuple((i//2+k)%2 for i,k in zip(w,v)) in image:bad+=1
    assert ok and not ok&(ok-1)
    return len(image).bit_length()-1+2*e*r-(ok.bit_length()-1),bad!=ok

rng=Random(106)
found=False
for e in range(1,7):
    for m,r in [(1,1),(2,1),(1,2),(2,2)]:
        if e*r>7:continue
        for trial in range(14):
            C=[[tuple(rng.randrange(4) for _ in range(e)) for _ in range(r)] for _ in range(m)]
            x,wrong=calc(e,C)
            y=cost(2,3,0,e,0,C,2,True)[1]*4*e
            assert x==y,(C,x,y)
            if wrong and not found and e>1 and x>0:
                print('Omitting the carry fails:',e,C,'correct length',x)
                found=True
assert found
print('Depth-two congruences agree with direct ghost lengths.')
