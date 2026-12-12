from base import *
def high(g,k):
 a,b,c,d=(i//8 for i in g)
 return int(16*(2*a+3*d+int(k[0])+int(k[1])//4-c+int(k[2])//4-b+2*int(k[5])+8*(b*c+a*c+d*b)+4*d*d))%256
def sample():
 rng=np.random.default_rng(45)
 def elem():
    g=tuple(8*int(i)+j for i,j in zip(rng.integers(0,32,4),one))
    k=sec(g)+np.array([2,8,8,1,1,1])*rng.integers(0,64,6)
    return g,k%64
 for _ in range(500):
    x,y=elem(),elem()
    g,k=x;h,l=y
    assert high(*x)%64==L(*x),(g,k,high(*x),L(*x))
    v=vec(*y);v[3]=high(*y)
    assert (high(*x)+sym(g,256)[3]@v-high(*prod(x,y)))%256==0,(g,k,h,l)
 g=(41,48,144,25);k=np.array([46,24,40,56,58,18])
 print('gamma',high(g,k),L(g,k),(high(g,k)-L(g,k))//64)
if __name__=='__main__':sample()
gamma=((41,48,144,25),np.array([46,24,40,56,58,18]))
def obstruction(x,y):
 g,k=x
 return (L(g,k)+sym(g,256)[3]@vec(*y)-L(*prod(x,y)))%256//64
def ref(x):return (high(*x)-L(*x))%256//64
def conjugate(a,n):
 g,k=a;h,l=n
 u=mul(mul(g,h,256),inv(g,256),256)
 return u,(det(g,256)*l+(1-det(h,256))*k)%64
def change(a,n):
 m=conjugate(a,n)
 return int(ref(n)-ref(m)+obstruction(a,n)-obstruction(m,a))%4
def lift(g):return (g,sec(g))
def radical(j):return (one,np.diag([2,8,8,1,1,1])[j])
def generators(n):
 return [lift(g) for g in gens(n)]+[radical(j) for j in range(6)]
def shifts():
 for a in [lift((255,0,0,1)),lift((1,2,0,1)),*generators(4)]:
    print(a[0],a[1].tolist(),[change(a,g) for g in generators(8)],[change(a,g) for g in [gamma,*generators(16)[:4]]])
if __name__=='__main__':shifts()
