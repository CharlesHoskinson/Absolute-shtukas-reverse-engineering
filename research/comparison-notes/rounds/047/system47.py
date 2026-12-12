from points import *
import numpy as np,json
def move(z,k,p):
 i,r,s,t,a,b,c,d=z
 y=[(-i,r,s,t,-a,-b,c,d),(i,r,-s,t,a,b,-r*pow(c,-1,p),i*d),(i,r,s,-t,a,-b,c,d),(i,r,s,t,-a,b,c,d),(i,r,s,-t,a,b,-c,d),(i,-r,s,t,-i*a,-s*pow(b,-1,p),c,d)][k]
 return tuple(x%p for x in y)
def coord(g,k):
 a,b,c,d=(i//8 for i in g)
 u,v,w,j,l,t=k
 assert u%2==0 and (v-4*c)%8==(w-4*b)%8==0
 return np.array([a,b,c,d,u//2,(v-4*c)//8,(w-4*b)//8,j,l,t])%4
def graph(p):
 P,Q=start(p)
 g,k,x=info(P,Q,p)
 W={x:coord(g,k)}
 actions=json.loads((here/'actions.txt').read_text().splitlines()[-1])
 todo=[x];edges=[]
 for j,z in enumerate(todo):
    for h,(M,C) in enumerate(actions):
        y=move(z,h,p)
        m=W[z]@M%4
        if y in W:assert np.array_equal(m,W[y]),(p,z,h,m,W[y])
        else:W[y]=m;todo.append(y)
        if h<5:edges.append((j,todo.index(y),int(W[z]@C%4)))
 assert len(todo)==128
 return todo,edges
def build(n):
 primeset=list(primes())[:n]
 dataset=[]
 for p in primeset:
    Z,edges=graph(p)
    dataset.append((p,Z,edges))
 return dataset
if __name__=='__main__':
 data=build(32)
 print(json.dumps(data,separators=(',',':')))
