from eight import *
from itertools import product
def coord(x):
 g,k=x
 a,b,c,d=(i//8 for i in g)
 u,v,w,j,l,t=map(int,k)
 assert u%2==0 and (v-4*c)%8==(w-4*b)%8==0
 return np.array([a,b,c,d,u//2,(v-4*c)//8,(w-4*b)//8,j,l,t])%4
def size(M):
 M=M.copy()%4
 r=0
 for p in [1,2]:
    while np.any(M% (2*p)):
        i,j=np.argwhere(M%(2*p))[0]
        t=M[i]*int(M[i,j]//p)%4
        M=(M-(M[:,j:j+1]//p)*t)%4
        r+=3-p
 return 2**r
X=generators(8)
D=np.array([coord(x) for x in X])
print('basis',D.tolist())
assert size(D)==4**10
for x in X:
 v=vec(*x);a,b,c,d=(i//8 for i in x[0])
 print(x[0],x[1].tolist(),v.tolist())
 assert not np.any(v[1:4]%16) and (v[4]-4*c)%8==0 and high(*x)%64==L(*x)
for a,b,c,d,e,f,g,h in product(range(2),repeat=8):
 assert (c*f+d*h+(a+d)*(g+f)-c*e-d*g-a*f-b*h+b*g+c*f+a*g+c*e+d*f+b*h+d*h-b*g)%2==0
S=[];possible=[]
for a,b,c,d in product(range(1,8,2),range(0,8,2),[0,4],[1,5]):
 s=lift((a,b,c,d))
 row=np.array([change(s,n) for n in X])
 T=np.array([coord(conjugate(s,n))-coord(n) for n in X]).T
 if size(T)==size(np.vstack([T,row])):possible.append(s[0])
 S.append(row)
 print(s[0],''.join(map(str,row)),change(s,gamma))
S=np.array(S)
print('orbit',len(set(map(tuple,S))),'span',size(S),'double',size(2*S),'degree over K',64*4*size(S))
print('possible descent cosets',possible)
sample()
assert possible==[one] and len(set(map(tuple,S)))==64
span={tuple([0]*10)}
for row in S:
 if tuple(row) not in span:
    span={tuple((np.array(r)+i*row)%4) for r in span for i in range(4)}
assert len(span)==size(S)==256 and len({tuple(2*np.array(r)%4) for r in span})==size(2*S)==4
print('explicit span enumeration agrees')
