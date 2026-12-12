from band import lower
from pathlib import Path
from collections import defaultdict
from math import gcd
import csv,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from hodge_grid import norm,P
from fractions import Fraction as F
old=set()
for row in list(csv.reader((here.parents[1]/'hodge-grid-4194304.tsv').open(),delimiter='\t'))[1:]:
    _,_,h,l,r,j,D=map(int,row)
    if 4*l<=h<=8*l:old.add((l,h,h*j//D))
data=[tuple(map(int,r)) for r in list(csv.reader((here/'compact.tsv').open(),delimiter='\t'))[1:]]
assert len(data)==len(set(data))
assert {r for r in data if r[1]<=2**22}==old
print('overlap exact',len(old))
for b in range(23,27):
    groups=defaultdict(list)
    for l,h,u in data:
        if 2**(b-1)<h<=2**b:
            assert 0<u<h and gcd(l,h)==1 and 4*l<=h<=8*l
            lo,hi=norm(l,h,u,h)
            assert lo>0 and (lo>P or hi<P)
            groups[l,h].append((lo,hi,u))
    miss=[];sub=0
    for (l,h),rows in groups.items():
        x=lower(l,h)
        lo,hi,u=min(rows)
        assert x*F(22,7)*P<lo
        sub+=hi<P
        if x==0:miss.append((l,h,u,lo,hi))
    print(b,len(groups),'triples',sum(map(len,groups.values())),'lifts',sub,'subunit triples',len(miss),'missed')
    for case in miss:print('unresolved by band',*case)
