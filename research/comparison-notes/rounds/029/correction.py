import sys;sys.path.insert(0,'rounds/029')
from mask import *
sys.path.insert(0,'brox/ad742051/computations/CP-A43')
from good_chars import alphabeta
def act(p,G,K):
    if p==0:want=[(1,0)]
    elif p==2:want=[tuple(k2(a,g)%2 for a in (-51170,42)) for g in ((-1,0,0),(5,1,0),(1,2,0),(1,0,1))]
    else:want=[tuple(y%2 for y in x) for x in zip(*(kodd(a,p,PLACES[p][0]) for a in (-51170,42)))]
    actual=[alphabeta(g,2*(B[tuple(x%32 for x in g)]+trans(k-eps(g)))[:,9]%32) for g,k in zip(G,K)]
    return want==actual

U=[-1,2,3,5,7,17,43]
B=verify_global()
def sat(A):
 A=A.copy()
 while True:
  for i in range(1,1<<A.shape[1]):
   ids=[j for j in range(A.shape[1]) if (i>>j)&1]
   u=A[:,ids].sum(axis=1)
   if not np.any(u%2):
    A[:,ids[0]]=u//2
    break
  else:return A%8
mats=[];Tors=[];targets=[];choices=[]
for p in (2,3,5,7,17,43,0):
 B0,gs,ks=local_data(p)
 W=sym(B0,8,False)
 D=np.vstack([sym(g,2**16)-np.eye(5,dtype=np.int64) for g in gs])
 if p==2:assert all(np.any((D@np.array([i>>j&1 for j in range(5)]))%4) for i in range(1,32))
 D=sat(D if p else D[:,::2])
 Tors.append(D)
 V=[]
 for a in U:
  if p==2:r=[k2(a,g) for g in ((-1,0,0),(5,1,0),(1,2,0),(1,0,1))]
  elif p==0:r=[int(a<0)]
  else:r=kodd(a,p,PLACES[p][0])
  V+= [np.kron(r,W[:,j]*mult) for j,mult in enumerate([1,4,2,4,1])]
 mats.append(np.stack(V,axis=1)%8)
 out={}; details=[]
 for G,K,frame,r,o in variants(p,(-1,1)):
  if p==5 and (o[1]%2 or o[2]%2!=1):continue
  if not act(p,G,K):continue
  q=(differences(B,G,K)@W.T%2).ravel()
  target=q*4
  if p==7:target[-5:]-=np.array([0,0,0,4,1])
  details.append((frame,r,o,target))
  if not any(solve_many(D,(target-a)[:,None],8) is not None for a in out.values()):out[tuple(q)]=target
 masks={2:[589840],3:[274],5:[716,856,920,524],7:[165],17:[5,21],43:[393],0:[4]}[p]
 expected=[4*np.array([(m>>i)&1 for i in range(len(D))]) for m in masks]
 if p==7:expected[0][-5:]-=np.array([0,0,0,4,1])
 assert len(expected)==len(out)
 assert all(any(solve_many(D,(target-a)[:,None],8) is not None for a in expected) for target in out.values())
 if p in (5,17):
  summary=set()
  for frame,r,o,target in details:
   i,=[i for i,a in enumerate(expected) if solve_many(D,(target-a)[:,None],8) is not None]
   if p==5 and (frame,r%8,o[1],o[2]) in ((0,7,2,1),(1,5,0,3)):assert i==2
   if p==17 and o[1]%2:assert i==1
   summary.add((frame,r%8,o[0],o[1],o[2],i))
  print('frames',p,sorted(summary))
 choices.append(expected)
 print(p,'choices',len(out),'D',D.shape)

for i,j in it.product(range(4),range(2)):
 a=int(i in (1,2));b=int(i in (1,3))
 C=np.array([[0,0,0,6,5-4*a,2+2*a,4],[0,1,1,1,0,0,1],[1,2,2,0,0,3-2*b,0],[0,1,0,0,0,0,0],[0,5-4*j,3+4*j,2,7,0,0]])
 for V,T,c,idx in zip(mats,Tors,choices,[0,0,i,0,j,0,0]):
  diff=(V@C.T.ravel()-c[idx])[:,None]
  coeff=solve_many(T,diff,8)
  assert coeff is not None and not np.any((T@coeff-diff)%8)
print('8 solutions verified')

print('selected matrix i=2 h=1')
