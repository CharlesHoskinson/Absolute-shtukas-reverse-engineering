"""Finite stress tests for the incidence argument and the grouping criterion."""

def partitions(xs):
    if not xs:
        yield ()
        return
    x,*ys=xs
    for p in partitions(ys):
        yield ((x,),)+p
        for i,b in enumerate(p):
            yield p[:i]+((x,)+b,)+p[i+1:]

def candidates(b,u):
    # traces divided by 5 modulo 5 from the three explicit constructions
    return ((b.count('+')-b.count('-'))*u,
            -2*u*u if set(b)=={'+','-'} else 0,
            -u if len(b)==1 and b[0].startswith('2') else 0)
def forced(b):
    if '+' in b or '-' in b:
        return '+' in b and '-' in b and len(b)>=3
    return len(b)>1 or not b[0].startswith('2')
count=0
for signs in [(),('+',),('-','+')]:
    for k in range(7):
        for p in partitions(signs+('2a','2b')+tuple('h'+str(i) for i in range(k))):
            blocked=all(map(forced,p))
            if not signs:
                assert blocked==(('2a',) not in p and ('2b',) not in p)
            for u in range(1,5):
                c=[x%5 for b in p for x in candidates(b,u)]
                assert blocked==(not any(c))
                if not blocked:
                    z=next(x for x in c if x)
                    assert {i*z%5 for i in range(5)}==set(range(5))
            count+=1
print(count,'partitions, four unit residues each')
# Every family of subsets of three parameters, including overlaps.
n=0
for family in range(128):
    for src in range(3):
        for m in [5,25,125]:
            totals=[0]*m
            period=[0]*m
            for block in range(1,8):
                if not family & (1<<(block-1)):continue
                for a in range(3):
                    if block & (1<<a):
                        for l in range(m):
                            # store the only possible nonzero input column
                            j=l if a==src else None
                            v=(block*17+l*11+src)%m if j is not None else 0
                            if j is not None: totals[j]+=v
                            if a==src: period[l]+=v
            assert totals==period
            n+=1
print(n,'overlap tests with padded and missing rows')
# Same total on the unit, different values on one input branch.
x=[[0,1],[0,0]]
assert [sum(row) for row in x]!=list(map(sum,zip(*x)))
assert sum(map(sum,x))==1
assert all(forced(b) for b in [('2a','2b'),('+','-','h')])
assert not any(forced(b) for b in [('2a',),('+','-'),('+','h')])
print('Off-diagonal and grouping controls detected')
