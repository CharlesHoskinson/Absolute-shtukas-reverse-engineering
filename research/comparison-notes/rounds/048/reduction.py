from check import point,load,here,json
import sys
sys.path.insert(0,str(here.parent/'047'))
from search47 import system,data
from baseclasses import extra
def run():
 rows=load()
 ds=data()
 _,_,n,Q=system(ds,extra)
 ids=['X','F5','F6','F11','t','a','c','w','split','zeta']
 B=Q[[n.index(k) for k in ids]].sum(axis=0)
 for j,(p,Z,_) in enumerate(ds):
    coeff={m:[x.numerator*pow(x.denominator,-1,p)%p for x in row] for m,row in rows.items()}
    for k,z in enumerate(Z):assert (point(p,z,coeff)[0]-B[128*j+k])%2==0
 print('parity verified on',len(B),'places',ids)
if __name__=='__main__':run()
