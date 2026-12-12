from expand import *
from baseclasses import extra
def family(p,Z):
 I=model(p,Z);E=extra(p,Z);return {**{k:E[k] for k in ['3','5','7','w','split','89','extra']},**{k:v for k,v in I.items() if k[0]!='F'},**I}
def inspect():
 U,b,n,L=system(data(),family)
 indices={'X':1,'F5':1,'F6':1,'F11':1,'t':1,'a':1,'c':1}
 R=b-U[[n.index(k) for k in indices]].sum(axis=0)
 assert not np.any(R%2)
 R=(R//2%2).reshape(-1,5)
 reduce,K=binary(L)
 print('residual rank',5-len(binary(R.T)[1]))
 for h,k in enumerate(['S','U','A','C','D']):
    x,m=reduce(vec(R[:,h]))
    print(k,'missing' if x else [n[j] for j in which(m)])
 # Central step U squared
 J=np.array([np.array(e)[1::5,1]+128*j for j,(p,Z,e) in enumerate(data())]).ravel()
 x,m=reduce(vec(R[:,1]^R[J,1]))
 print('U2','missing' if x else [n[j] for j in which(m)])
 P=np.vstack([R[:,2:].T,R[:,1]^R[J,1]])
 assert not binary(P)[1]
 for row,keys in zip(P,['7 X t b zeta 00x1 10x3','t b c d 00x1','7 t b c d 00x1 10x3','3 5 X t b c zeta 00x1 10x3']):
    assert not np.any((row-L[[n.index(k) for k in keys.split()]].sum(axis=0))%2)
 print('four independent central targets')
if __name__=='__main__':inspect()
