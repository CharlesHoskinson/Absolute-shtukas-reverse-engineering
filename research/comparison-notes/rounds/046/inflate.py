from invariant import *
def times(g,h):return mul(g,h,8)
def pw(g,m):
 x=one
 for _ in range(m):x=times(x,g)
 return x
def frame():
 G={}
 s,t,a,c,d=[red(x[0],8) for x in Y]
 R=times(s,t)
 for k,e,i,j,l in product(range(4),range(2),range(2),range(2),range(2)):
    g=pw(R,k)
    for h,b in zip((s,a,c,d),(e,i,j,l)):g=times(g,pw(h,b))
    assert g not in G
    G[g]=(k,e,((e+k)%2,k%2,i,j,l))
 return G
G=frame()

def factor(g,h):
 k,e,x=G[g];l,f,y=G[h]
 m,u,z=G[times(g,h)]
 q=k+(-1)**e*l
 assert q%4==m and u==(e+f)%2 and all((a+b)%2==c for a,b,c in zip(x,y,z))
 return np.array([a*b for a,b in zip(x,y)]+[2*x[i]*y[j] for i,j in pairs]+[2*(q//4)])%4
def testlocal(out):
 for x,y in product(G,repeat=2):factor(x,y)
 Z=np.zeros(15,dtype=int)
 def powerc(g,m):
    return sum((factor(pw(g,i),g) for i in range(m)),Z)%4
 def check(g):return factor(g,g)%2
 rows=[]
 for p in [0,3,5,7,17,43]:
    for j in range(2 if p in (0,7,17) else 1):
        def shear(g):return times(times(inv(A,8),g),A) if j else red(g,8)
        if p==0:
            F=shear(S[0]);I=one;v=check(F)
        else:
            I=shear(mat(p,0,2 if p in (3,5,43) else 1))
            F=shear(mat(p,1,0))
            assert I in G and F in G
            assert times(F,I)==times(pw(I,p),F)
            r=(factor(F,I)-powerc(I,p)-factor(pw(I,p),F))%4
            if p%4==3:v=r%2
            else:
                assert not np.any(r%2);v=r//2
        rows.append(v)
        print('condition',p,j,F,I,digits(v))
 print('rank',binrank(rows),'remaining',15-binrank(rows))
 assert all(not np.any(np.array(rows)@np.array(list(map(int,k)))%2) for k in out)
 basis=list(out)
 for k in product(range(2),repeat=15):
    if not np.any(np.array(rows)@k%2) and binrank(basis+[k])>binrank(basis):
        print('additional',digits(k));basis.append(k)
if __name__=='__main__':testlocal(test())
def checksum():
 s,t,a,c,d=Y
 ident=one,np.zeros(6,dtype=int)
 def ev(word):
    x=ident;v=0
    for y,sign in word:
        if sign<0:
            z=invx(y);v-=obstruction(y,z);y=z
        v+=obstruction(x,y);x=prod(x,y)
    assert red(x[0],8)==one
    return x,int(v-ref(x))%4
 def bracket(x,y):return [(x,1),(y,1),(x,-1),(y,-1)]
 W=[bracket(x,y) for x,y in [(s,c),(t,a),(t,c),(a,c)]]+ [[(s,1),(t,1)]*4]
 total=0
 x=gamma
 for w in W:
    n,b=ev(w);print('relator',n[0],n[1].tolist(),b);total+=b
    x=prod(x,invx(n))
 print('corrected argument',x[0],x[1].tolist(),coord(x).tolist(),'constant',total%4)
 assert total%4==0 and list(coord(x))==[0,2,2,0,0,0,0,0,2,2]
 assert np.all((coord(gamma)-sum(rels[i] for i in (6,8,9,11,14))-coord(x))%4==0)
if __name__=='__main__':checksum()
