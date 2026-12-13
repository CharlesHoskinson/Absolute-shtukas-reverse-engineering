from functools import cache
from math import gcd
from pathlib import Path

# Exact decision by the flag recurrence. No search cutoff or prefix pruning.
@cache
def occurs(w,f):
    if not w: return True
    for i,k in enumerate(w):
        if k==i+1:continue
        if k==0:
            return i+1<=f and occurs(tuple(x-i-1 for x in w[i+1:]),f)
        j=k-1
        assert j>i and w.index(j)>i
        v=list(w)
        v[w.index(j)],v[i]=k,j
        if w[j]>w[k] and occurs(tuple(v),f):return True
        v[j],v[k]=v[k],v[j]
        return occurs(tuple(v),f)
    raise AssertionError(w)

def test(n,m,f): return occurs(tuple((i+m)%n for i in range(n)),f)
assert test(12,5,4) and test(5,2,4)
assert not test(17,7,4) and test(17,7,5)
print('Farey parents exist in degree four. Child first possible in degree five.')

def descend(n,m,f):
    while True:
        assert n*n<f*m*(n-m) and 2*m<=n and gcd(n,m)==1
        if 2*n>f*m:
            d=f*m-n
            assert m<d<n
            n,m=d,min(m,d-m)
        elif f>5:f-=1
        else:return n,m

cert=set()
for row in (Path(__file__).parent.parent/'117/paths.txt').read_text().splitlines():
    n,m,f,_=row.split()
    if int(f)<=5:cert.add((int(n),int(m)))
assert descend(101,13,10)==(29,13)
for f in range(5,26):
    for m in range(1,27):
        for n in range(2*m,f*m):
            if gcd(n,m)==1 and n*n<f*m*(n-m):
                assert descend(n,m,f) in cert
print('All sampled descents end in degree-five certificates.')

# Coordinate cycles have balanced visits. Large overlapping old planes
# explicitly test the case where pairwise disjointness fails.
for f in range(5,21):
    for d in range(2,f+1):
        if f%d:continue
        for m in range(1,d):
            if d>=(f-1)*m:continue
            def omitted(j,x):
                i=(x-j)%d
                return (i+1)*m//d != i*m//d
            # For each old axis the quotient is a coordinate block modulo
            # the diagonal. The visited lines cycle without repetition.
            axes=[[j for j in range(f) if omitted(j,x)] for x in range(d)]
            assert all(len(row)==f*m//d for row in axes)
            for direction in (1,-1):
                counts=[0]*d
                for a in range(1,2*(f*m-d)+1):
                    for x,row in enumerate(axes):
                        counts[x]+=int(direction*a%f in row)
                    poles=[(v+i)//(len(row)-1) for v,row in zip(counts,axes) for i in range(len(row)-1)]
                    assert max(poles)-min(poles)<=1
                    assert sum(poles)==a*m
print('Coordinate quotients with overlapping old planes stay balanced.')
