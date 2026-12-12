"""Compare the global bottom correction with odd free values."""
import sys
from pathlib import Path
base=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(base/'rounds/034'))
from projected import build,ir,constraints,Counter
_,elem,_,E=build()
def bottom(g):
    return E(elem(g))[1][1]
# Matrix part at two. The norm sign u is handled separately.
for a,c,d in [(31,0,1),(1,0,5),(1,2,1),(1,10,1)]:
    print((a,c,d),bottom((a,0,c,d)))
def symbol2(x):
    while x%2==0:x//=2
    return int(x%8 in (3,5))
roots={x%8 for x in range(16) if (x*x-25585)%16==0}
assert roots=={1,7} and all(symbol2(160+x)==0 for x in roots)
out=constraints(E,ir.quadratic_phases())
data=Counter((r[1],symbol2(r[1]),b[2]//32,b[3]//32) for r,b in out.values())
print('bottom character, Hilbert with 2, R7, R17',data)
for a in (1,31):
    for d in range(1,32,4):
        for c in range(0,32,2):
            assert bottom((a,0,c,d))==0
assert data==Counter({(15351,0,1,1):128,(153510,1,0,0):128,(15,0,1,1):128,(6,1,0,0):128})
assert all(delta^e==1 and e==f for (_,delta,e,f) in data)
print('256 triangular matrices. All 512 assignments give delta + e = 1 mod 2.')
