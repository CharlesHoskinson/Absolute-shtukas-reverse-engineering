"""Enumerate cyclic subgroups by primitive torsion vectors modulo unit scaling."""
from collections import Counter
from fractions import Fraction as Q

def test(p,n):
    N=p**n
    # coordinates are root of unity, root of the period
    vectors=[(i,1) for i in range(N)]+[(1,j) for j in range(0,N,p)]
    counts=Counter()
    for i,j in vectors:
        a=0
        while a<n and j%p==0:
            a+=1
            j//=p
        counts[a]+=1
    assert counts[0]==N and counts[n]==1
    for a in range(1,n):
        assert counts[a]==p**(n-a)-p**(n-a-1)
    checked=0
    for e in [1,2,3,5]:
        for h in range(1,e*(n+2)+1):
            v=Q(h,e)
            bad=sum(c for a,c in counts.items() if v+n-2*a<=0)
            A=(n*e+h+2*e-1)//(2*e)
            assert bad==(p**(n-A) if A<=n else 0)
            checked+=1
    return len(vectors),checked
sizes=[test(p,n) for p in (5,7,11,13) for n in range(1,6)]
print(len(sizes),'levels,',sum(x for x,_ in sizes),'cyclic subgroups,',
      sum(y for _,y in sizes),'valuation comparisons')
