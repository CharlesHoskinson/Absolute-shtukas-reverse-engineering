"""Check the eta digit against the odd top coordinate at three on the A45 system."""
from pathlib import Path
import sys
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'brox/ad742051/computations/CP-A45'))
from check_next_digits import run,loc,hil,rad,local_gens
ref,sol=run()
hits=Counter()
for sw in (1,3):
 for p in (3,5,7,17,43):
    assert int(ref(local_gens(p,sw)[0])[int(p in (7,17))])%32==0
for x in sol:
 a,b,c,d,e=(rad((x>>(7*j))&127) for j in range(5))
 eta=hil(a,10)^hil(2*d,10)
 h=hil(a,-1)^hil(2*c,-5)
 z=hil(b,2)
 rows=tuple(loc(b if p in (7,17) else a,p)[0] for p in (3,5,7,17,43))
 hits[(eta,h,z,*rows)]+=1
print('eta H Z odd rows',hits)
assert hits==Counter({(a,a,b,a,0,b,b,0):128 for a in (0,1) for b in (0,1)})
