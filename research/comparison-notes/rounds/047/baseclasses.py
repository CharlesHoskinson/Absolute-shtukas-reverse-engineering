from search47 import *
from detect import rank
def extra(p,Z):
 _,r,*_=np.array(Z,dtype=np.int64).T
 h=r*pow(4,-1,p)%p*215%p
 return {**unit(p,Z),'3':0*r+3,'5':0*r+5,'7':0*r+7,'split':12+5*r}
U,b,n,L=system(data(),extra)
indices=[[x] for x in 'tabcd']+[['zeta'],['F0'],['F2'],['F3'],['F4','F5','F6','F7'],['F12'],['F8','F9','F13'],['F14'],['J0'],['89'],['extra']]
red,ker=binary([L[[n.index(k) for k in keys]].sum(axis=0) for keys in indices])
assert not ker
basis=[]
for name in ['3','5','7','w','split','89','extra']:
 x,m=red(vec(L[n.index(name)]))
 assert not x
 print(name,hex(m))
 basis.append(m)
print('independent',rank(basis))
assert rank(basis)==7
