from system47 import *
sys.path.insert(0,str(here.parent/'030'))
from rank import A as cols
def vec(x):return int.from_bytes(np.packbits(x%2,bitorder='little').tobytes(),'little')
def which(n):
 while n:
    t=n&-n;yield t.bit_length()-1;n-=t
def binary(U):
 P={};ker=[]
 def reduce(x,m=0):
    while x:
        i=x.bit_length()-1
        if i not in P:break
        a,b=P[i];x^=a;m^=b
    return x,m
 for j,row in enumerate(U):
    x,m=reduce(vec(row),1<<j)
    if x:P[x.bit_length()-1]=x,m
    else:ker.append(m)
 return reduce,ker
def solve(U,b,names):
 red,K=binary(U);x,m=red(vec(b))
 print('columns',len(U),'binary rank',len(U)-len(K),'binary solution',None if x else [names[j] for j in which(m)])
 if x:return
 def val(m):return U[list(which(m))].sum(axis=0)
 W=np.vstack([U,*[val(k)//2%2 for k in K]])
 red2,L=binary(W)
 x,w=red2(vec((b-val(m))//2))
 print('additional rank',len(W)-len(L)-len(U)+len(K),'quartic solvable',not x)
 if not x:
    v=np.zeros(len(U),dtype=int)
    v[list(which(m))]+=1
    for j in which(w):
        if j<len(U):v[j]+=2
        else:v[list(which(K[j-len(U)]))]+=1
    assert not np.any((v@U-b)%4)
    print('solution',[(a,int(q%4)) for a,q in zip(names,v) if q%4])
    return v%4
def unit(p,Z):
 i,r,s,t,a,b,c,d=np.array(Z,dtype=np.int64).T
 h=r*pow(4,-1,p)%p*215%p;k=s*215%p
 def inv(x):return np.array([pow(int(v),-1,p) for v in x])
 u=r*inv(1+s)%p
 items={'X':(1+i*u+t*d*inv(c)%p)%p*inv(1+i)%p*(c+1)%p*inv(c*c)%p}
 for key,x in zip('tabcd',[t,a,b,c,d]):items[key]=x
 items['zeta']=(1+i)*inv(t)%p
 basis=np.array([0*i+1,i,h,h*i,k,k*i,h*k,h*k*i])%p
 for j,row in enumerate(cols):
    items['F'+str(j)]=np.array([x.numerator*pow(x.denominator,-1,p)%p for x in row])@basis%p
 items['J0']=1+i*b
 items['J1']=160+k
 items['J2']=6+i*h*s%p
 items['J4']=(-24+22*r+(-12+23*r)*t)%p
 items['J5']=(106+3*h+(65+2*h)*i*t)%p
 items['w']=36+h
 items['89']=0*h+89;items['extra']=20+h
 return items
def system(data,fn=unit):
 blocks=[];answers=[];logs=[]
 for p,Z,edges in data:
    I=fn(p,Z)
    i=np.array(Z)[:,0]
    V=np.array(list(I.values()))%p
    assert np.all(V)
    t=V*0+1
    for bit in bin((p-1)//4)[2:]:
        t=t*t%p
        if bit=='1':t=t*V%p
    Q=(t==i)+2*(t==p-1)+3*(t==p-i)
    assert np.all((t==1)|(Q!=0))
    a,b,y=np.array(edges).T
    blocks.append((Q[:,b]-Q[:,a])%4)
    answers.append(y);logs.append(Q)
 return np.hstack(blocks),np.concatenate(answers),list(I),np.hstack(logs)
def data():return json.loads((here/'data.json').read_text())
if __name__=='__main__':
 U,b,n,L=system(data())
 solve(U,b,n)
 print('log rank',len(n)-len(binary(L)[1]))
