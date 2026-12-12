from read import *
# Generator check for the fourth coordinate, including all translation steps.
H=[(1,0,4,1),*GENS[:4],(31,0,28,1),(5,0,8,1),(1,0,24,5),(29,2,24,5)]
def sec(g):return np.r_[V[g][1],0,0,0]
def test4():
 for g,k in [(g,sec(g)) for g in H]+[((1,0,0,1),row) for row in np.diag([2,8,8,1,1,1])]:
    x=z(g,k)
    assert not np.any(x[[1,2,3]]%8)
    assert x[3]%16==8*(g[3]//4%2)
    assert x[4]%4==2*(g[2]//4%2)
    L4(g,k)
 count=0
 for g in B:
    a,b,c,d=g
    if c%4:continue
    k=sec(g)
    x=z(g,k)
    assert not np.any(x[[1,2,3]]%8)
    assert x[3]%16==8*(d//4%2)
    assert x[4]%4==2*(c//4%2)
    L4(g,k)
    M=sym(g,64,False)-I
    assert not np.any(M[4]*np.array([1,8,8,16,4])%64)
    assert M[4,3]*8%64==32*(c//4%2)
    assert M[4,4]*2%64==32*(d//4%2)
    count+=1
 print('L4 matrix checks',count,'translation checks',6)
 assert count==16384
def obstruction(g,k,h,l):
 u=mul(g,h,256)
 m=(k+det(g,256)*l)%64
 val=z(h,l);val[3]=L(h,l)
 r=L(g,k)+sym(g,256)[3]@val-L(u,m)
 assert r%64==0
 return int(r//64%4)
def testO():
 rng=np.random.default_rng(44)
 def elem():
    g=tuple(map(int,rng.integers(0,256,4)))
    g=(g[0]|1,g[1]&254,g[2]&252,(g[3]&252)+1)
    k=sec(lowg(g))+np.array([2,8,8,1,1,1])*rng.integers(0,64,6)
    return g,k%64
 def prod(g,k,h,l):return mul(g,h,256),(k+det(g,256)*l)%64
 for _ in range(2048):
    a,b,c=elem(),elem(),elem()
    assert (obstruction(*a,*b)+obstruction(*prod(*a,*b),*c)-obstruction(*a,*prod(*b,*c))-obstruction(*b,*c))%4==0
 a=((1,2,0,1),np.array([0,0,1,0,0,0]))
 b=((1,0,0,1),np.array([0,8,0,0,0,0]))
 d=(obstruction(*a,*b)-obstruction(*b,*a))%4
 print('quartic identity samples',2048,'commutator',d)
 assert d==1
test4()
testO()
def combine():
 vals=[calc(p) for p in (0,2,3,5,7,17,43)]
 assert sum(t for t,h in vals)%8==2 and len(words)==6
 g=(1,0,0,1);k=np.zeros(6,dtype=np.int64);carry=0
 for h,l in words:
    carry+=obstruction(g,k,h,l)
    k=(k+det(g,256)*l)%64
    g=mul(g,h,256)
 print('product',g,k.tolist(),'carry',carry%4)
 assert g==(41,48,144,25) and k.tolist()==[46,24,40,56,58,18] and carry%4==0
combine()
