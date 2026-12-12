"""Compute the AP189 correction class from the actual A210 constraints."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'brox/ad742051/computations/A36'))
from check_strict_714_64 import *
def differences(B,G,K):
    D=np.vstack([sym(g,64)-np.eye(5,dtype=np.int64) for g in G])
    beta=np.vstack([(B[tuple(x%32 for x in g)]+trans(k-eps(g)))[:,9:10]%32 for g,k in zip(G,K)])
    v=solve_many(D,2*beta,32)
    r=(2*beta-D@v)%64
    assert not np.any(r%32)
    return (r//32).reshape(-1,5)
def main():
    B=verify_global()
    states={0:{0}}
    for p in (2,3,5,7,17,43,0):
        out=set()
        for G,K,frame,r,o in variants(p,(-1,1)):
            if p==5 and (o[1]%2 or o[2]%2!=1): continue
            q=differences(B,G,K)
            flag=0
            if p in (3,5,7,43,0):
                flag=int(q[-1,3])
                if p==5:
                    F,I=kodd(PARAMS[1],p,PLACES[p][0])
                    flag^=(F*int(q[1,1]+q[1,2])+I*int(q[0,1]+q[0,2]))%2
                flag<<=(0,3,5,7,43).index(p)
            out.add((local_bits(B,p,G,K,3),flag))
        print('place',p,'joint outcomes',len(out),'local masks',sorted(set(a for _,a in out)))
        nxt={}
        for c,d in out:
            for a,ls in states.items():
                nxt.setdefault(a^c,set()).update(b^d for b in ls)
        states=nxt
    assert {x for x in states if x<16}=={3}
    print('allowed masks',sorted(states[3]))
if __name__=='__main__':main()
