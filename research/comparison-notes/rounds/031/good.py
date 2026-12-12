from defect import *
import curve
from rank import A as cols
def row(p,i,r,s):
    bases=[1,i,r,r*i,s,s*i,r*s,r*s*i]
    values=[sum(x.numerator*pow(x.denominator,-1,p)*y for x,y in zip(a,bases))%p for a in cols]
    assert all(values)
    return sum(int(pow(x,(p-1)//2,p)!=1)<<j for j,x in enumerate(values))
def equations(p,i,r,s,twist=Id):
    P,Q=curve.change(*curve.base(p,i,r,s),twist)
    g=curve.frob(P,Q)
    x,j,k=curve.observe(P,Q)
    assert x==(curve.F(i),curve.F(4*r)/215,curve.F(s)/215)
    assert not np.any((np.array(k)-sec(g))[:3]%[2,8,8]),(g,k,sec(g))
    for n,a in enumerate(flips):
        U,V=curve.change(P,Q,inv(a,32))
        y,j1,k1=curve.observe(U,V)
        assert y==tuple(-t if m==n else t for m,t in enumerate(x))
        b=conj(a,g)
        assert curve.frob(U,V)==red(b)
        kk=(det(a,32)*np.array(k)+(1-p)*sec(a))%32
        assert not np.any((kk-np.array(k1))[:3]%[4,16,16]),(p,n,kk,k1)
        d=defect(a,g,np.array(k))
        signs=[i,r,s];signs[n]*=-1
        yield row(p,i,r,s)^row(p,*signs),d^j^j1
def lin(rows):
    piv={}
    for a,b in rows:
        while a:
            j=a.bit_length()-1
            if j not in piv:piv[j]=a,b;break
            v,t=piv[j];a^=v;b^=t
        if not a:assert not b,('inconsistent',len(piv))
    sol=0
    for j,(a,b) in sorted(piv.items()):
        sol|=(((a&sol).bit_count()+b)%2)<<j
    assert all((a&sol).bit_count()%2==b for a,b in rows)
    return len(piv),sol
def primes():
    for line in Path(__file__).parents[1].joinpath('030/rank.txt').read_text().splitlines():
        _,p,_,i,r,s,_,mask=line.split()
        u=tuple(map(int,(p,i,r,s)))
        assert row(*u)==int(mask,16)
        yield u
def run():
    rows=[]
    for u in primes():
        eq=list(equations(*u))
        assert eq==list(equations(*u,twist=(5,4,8,13)))
        print('prime',*u,'rhs',*(b for a,b in eq),flush=True)
        rows+=eq
    return rows
if __name__=='__main__':
    rank,sol=lin(run())
    print('rank',rank,'solution',hex(sol))
