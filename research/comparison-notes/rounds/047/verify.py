from search47 import *
from detect import rows,rank
def bound():
 P=[-1,2,3,5,7,17,43,89]
 masks=[]
 for p in (3,5,43):
    v=sum((pow(x if x!=p else -1290//p,(p-1)//2,p)!=1)<<j for j,x in enumerate(P))
    print('Hilbert',p,format(v,'08b')[::-1]);masks.append(v)
 assert rank(masks)==3 and rank(rows())==6
 print('upper bound',2*len(P)-1-3-5+15-6)
def verify():
 U,b,n,L=system(data())
 indices=[[x] for x in 'tabcd']+[['zeta'],['F0'],['F2'],['F3'],['F4','F5','F6','F7'],['F12'],['F8','F9','F13'],['F14'],['J0'],['89'],['extra']]
 V=[]
 for keys in indices:
    ids=[n.index(k) for k in keys]
    assert not np.any(U[ids].sum(axis=0)%2)
    V.append(vec(L[ids].sum(axis=0)))
 assert rank(V)==16
 ids=[n.index(k) for k in ('X','F5','F6','F11')]
 assert not np.any((U[ids].sum(axis=0)-b)%2)
 print('invariant rank',rank(V),'binary equations',len(b),'mask',hex(0x860))
 for j in ids:
    assert np.any((U[ids].sum(axis=0)-U[j]-b)%2)
 print('omission controls',len(ids))
if __name__=='__main__':bound();verify()
