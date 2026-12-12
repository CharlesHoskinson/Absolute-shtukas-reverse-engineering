from logs import *
def get(ids):
 M=[];key=[]
 for j in ids:
    A=np.load(tmp/f'{j}.npy').astype(np.int32)
    M.extend(A)
    key.extend((j,k+1) for k in range(len(A)))
 return np.array(M),key
def edges(U,ds):
 I=np.array([np.array(e)[:,0]+128*j for j,(p,Z,e) in enumerate(ds)]).ravel()
 J=np.array([np.array(e)[:,1]+128*j for j,(p,Z,e) in enumerate(ds)]).ravel()
 b=np.array([np.array(e)[:,2] for p,Z,e in ds]).ravel()
 return (U[:,J]-U[:,I])%4,b
def linear(U,b):
 red,K=binary(U)
 x,m=red(vec(b))
 if x:return None
 a=U[list(which(m))].sum(axis=0)
 W=np.array([U[list(which(k))].sum(axis=0)//2%2 for k in K])
 if len(W):W=np.vstack([U,W])
 else:W=U
 red2,_=binary(W)
 x,w=red2(vec((b-a)//2))
 if x:return None
 v=np.zeros(len(U),dtype=int)
 v[list(which(m))]+=1
 for j in which(w):
    if j<len(U):v[j]+=2
    else:v[list(which(K[j-len(U)]))]+=1
 assert not np.any((v@U-b)%4)
 return v%4
