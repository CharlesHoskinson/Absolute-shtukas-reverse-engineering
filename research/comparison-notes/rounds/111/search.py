from check_absolute import cost,extend
from itertools import product
from random import Random
rng=Random(111)
for e in range(2,9):
    best=[0]*4
    for i in range(40):
        x=tuple(rng.randrange(16) for k in range(e))
        C=[[x]]
        def levels(b):
            ds=cost(2,3,0,e*b,0,extend(C,b),4,False)[0]
            return [sum((y-x)*2**(a-j) for j,(x,y) in enumerate(zip(ds,ds[1:a+1]),1)) for a in range(5)]
        lo,hi=levels(1),levels(3)
        g=[3*x-y for x,y in zip(lo,hi)]
        gains=[y-x for x,y in zip(g,g[1:])]
        if any(t>2**j for j,t in enumerate(gains)):
            print('failure',e,x,lo,hi,g,gains,flush=True);raise AssertionError("paired gain")
        best=list(map(max,zip(best,gains)))
    print(e,best,flush=True)
