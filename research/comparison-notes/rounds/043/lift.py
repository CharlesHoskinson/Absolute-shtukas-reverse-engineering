from probe import *
sys.path.insert(0,str(base/'brox/417f46b5/computations/CP-IR03'))
from tame import TameField, power as pw,multiply as times,divide,LAMBDA,MU,Q,tame_log
C=np.array([[0,7,0,0,2,0,4],[0,1,1,1,0,0,0],[0,1,1,1,0,0,0],[0,1,1,1,0,0,0],[0,1,4,6,0,0,4]])
offs={3:(0,1,0),5:(1,2,5),7:(1,7,5),17:(0,7,3),43:(0,4,3)}
def test(p,s):
 f=TameField(p);o=1 if p in (7,17) else 31
 d,l,m=offs[p]
 def rt(a,n=0):return times(pw(f.rational(a),Q(1,2)),f.zeta(2,1) if n%2 else f.rational(1))
 r=rt(LAMBDA,l);u=rt(MU,m);i=f.zeta(4,o)
 S=times(rt(3,s),rt(5))
 D=f.sqrt_two(o)
 assert f.equal(rt(2,d),D)
 a1=times(f.rational(Q(215,4)),r)
 a3=times(a1,u)
 B,gs,_=local_data(p)
 gG=[mul(mul(inv(B,128),g,128),B,128) for g in gs]
 M=np.vstack([sym(g,128)-np.eye(5,dtype=np.int64) for g in gG])
 V=[]
 for j in (0,1):
    def h(x,y,R,S):
        a=f.rational(x);b=times(f.rational(y),R)
        n=f.add(a,b)
        if n is None:n=divide(pw(S,2),f.add(a,f.negate(b)))
        t=pw(n,Q(1,2))
        def act(z):return f.action(z,1-j,j)
        target=t if f.equal(act(R),R) else divide(act(S),t)
        assert f.equal(pw(act(t),2),pw(target,2))
        return f.offset(act(t),target,2,o)
    x=h(Q(45,7),Q(1,7),a1,S)^h(Q(6,5),Q(1,5),times(i,a3),times(S,D))
    y=x^h(27,1,a3,S)
    K=np.array([o*tame_log(a,p)[j] for a in U])
    K[1]+=(p-1)*(1-j)*d
    K[2]+=(p-1)*(1-j)*s
    V.extend(8*(np.array(weights)*(C@K)+np.array([0,8*x,0,8*y,0])))
 V=np.array(V)
 sol=solve_many(M,V[:,None],64)
 assert sol is not None
 z=(V-M@sol[:,0])%128
 assert not np.any(z%64)
 F,I=(z//64).reshape(2,5)
 val=0
 for a,k in ((-15,1),(-15351,3)):
    b,c=tame_log(a,p)
    val^=(F[k]*c+I[k]*(b+(p//2)*c))%2
 return int(val),F[[1,3]],I[[1,3]]
def dyadic():
 B,gs,_=local_data(2)
 W=sym(B,8,False)
 M=np.vstack([sym(g,64)-np.eye(5,dtype=np.int64) for g in gs])
 v=[]
 for g in G:
    K=np.array([k2(a,g) for a in U])
    target=K[0]*np.array([0,0,0,0,1])+k2(-5,g)*np.array([1,4,6,4,1])-k2(10,g)*np.array([0,0,0,4,1])
    v.extend(8*(W@(np.array(weights)*(C@K))-target))
 v=np.array(v)
 x=solve_many(M,v[:,None],64)
 assert x is not None and not np.any((M@x[:,0]-v)%64)
 print('w dyadic coboundary',x[:,0])
def defect():
 for a,b,x,y in [(1290,15,Q(45,7),Q(1,7)),(-714,30,Q(6,5),Q(1,5)),(714,15,27,1)]:
    assert x*x-a*y*y==b
 count=bad=0
 for a,b,c,d in it.product(range(1,16,2),range(0,16,2),range(0,16,2),range(1,16,2)):
    M=sym((a,b,c,d),16,False)-np.eye(5,dtype=np.int64)
    E=M*weights
    assert not np.any(E%8)
    A,B,S=c//2%2,b//2%2,(a*d-b*c-1)//2%2
    q=np.array([0,1,1,1,0,0,0])
    r=np.array([0,0,1,1,0,0,0])
    h=A*r+(S+A+B)*q
    correct=np.array([h,h+(A+B)*r])%2
    assert np.array_equal((E[[1,3]]@C//8)%2,correct)
    bad+=int(np.any(correct))
    count+=1
 assert bad>0
 print('w matrices',count,'uncorrected failures',bad)
if __name__=='__main__':
 defect()
 dyadic()
 for p in offs:
    vals=[test(p,s)[0] for s in (0,1)]
    print(p,vals)
    assert vals==[int(p in (3,5,7))]*2
 print('w proxy',sum(test(p,0)[0] for p in offs)%2)
