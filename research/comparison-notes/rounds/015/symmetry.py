from fractions import Fraction
from math import ceil
p=5
def val(j):
    e=0
    while j%p==0:
        j//=p
        e+=1
    return e
for n in (1,2):
    M=p**n
    for v,g in [(1,0),(5,1),(2,0)]:
        tau=g+Fraction(v,M)-2*n
        h=max(0,ceil(-tau))
        q=int(M*(v-h-tau))
        assert tau==0 or (tau+n-1<0 and v<=M)
        print('M',M,'v',v,'h',h,'from order',p if tau==0 else 1,
              'mixed',q*(M//p),'graded',sum(max(0,q-M*val(j)) for j in range(1,M)))
