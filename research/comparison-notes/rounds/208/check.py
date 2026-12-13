"""Exact CRT, lattice rounding and conservative field-charge checks without expanding H."""
from math import prod,isqrt
from sympy import primerange,primitive_root,n_order,divisors
from sympy.ntheory.modular import crt

def log_principal(base,target,j,s):
    # base generates 1+11^s. Solve one digit at a time.
    assert (target-1)%11**s==0
    a=0
    slope=(pow(base,1,11**(s+1))-1)//11**s
    inv=pow(slope,-1,11)
    mod=11**s
    for i in range(s,j):
        M=mod*11
        digit=((target*pow(base,-a,M)%M-1)//mod*inv)%11
        a+=digit*(mod//11**s)
        mod=M
    assert pow(base,a,mod)==target%mod
    return a

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def nearest(x,y):
    if y<0:
        return nearest(-x,-y)
    return (2*x+y)//(2*y)

def det(u,v):
    return u[0]*v[1]-u[1]*v[0]

def short(j):
    c=log_principal(5**10,3**10,j,1)
    x,y=(1,c),(0,11**(j-1))
    while True:
        if dot(x,x)>dot(y,y):
            x,y=y,x
        r=nearest(dot(x,y),dot(x,x))
        if r==0:
            assert abs(det(x,y))==11**(j-1)
            assert pow(3,10*x[0],11**j)==pow(5,10*x[1],11**j)
            return x
        y=tuple(b-r*a for a,b in zip(x,y))

def test(g,sign,r,j,u,v):
    # sign = 1 for A^g-B^g, -1 for A^g+B^g.
    ds=[int(d)*(1 if sign==1 else 2) for d in divisors(g)]
    ps=[p for p in primerange(100*g,10000*g) if (p-1)%(2*g)==0][:len(ds)]
    assert len(ds)==len(ps)
    step=8*prod((p-1)*p**r for p in ps)
    J=1
    while pow(5,step,11**(J+1))==1:
        J+=1
    mods=[8,49,3*5*17,11**J]
    vals=[3,7,1,17*sign]
    for p,d in zip(ps,ds):
        q=p**(r+1)
        z=pow(int(primitive_root(p)),(p-1)*p**r//d,q)
        assert int(n_order(z%p,p))==d and pow(z,g,q)==sign%q
        mods.append(q)
        vals.append(17*z*(1+p**r))
    t=int(crt(mods,vals)[0])
    Q=11**j
    target=t*pow(sign*17*(1+11**(j-1)),-1,Q)%Q
    m0=step*log_principal(pow(5,step,Q),target,j,J)
    R=isqrt(Q)
    offset=(400*step*R,100*step*R-m0)
    x=tuple(10*step*i for i in u)
    y=tuple(10*step*i for i in v)
    a=nearest(det(offset,y),det(x,y))
    b=nearest(det(x,offset),det(x,y))
    n,m=a*x[0]+b*y[0],m0+a*x[1]+b*y[1]
    assert n>2*m>0 and n%8==m%8==0 and t%49==7
    def ratio(mod):
        return t*pow(3,n,mod)*pow(17,-1,mod)*pow(5,-m,mod)%mod
    assert (pow(ratio(8),g,8)-sign)%8==(2 if sign==1 else 4)
    for p,d in zip(ps,ds):
        assert int(n_order(ratio(p),p))==d
        z=(pow(ratio(p**(r+1)),g,p**(r+1))-sign)%p**(r+1)
        assert z%p**r==0 and z!=0
    z=(pow(ratio(Q),g,Q)-sign)%Q
    assert z%11**(j-1)==0 and z!=0
    # log H <= 1+g(log t+n log 3). Discard all savings except at 11.
    cost=2**100*(2+g*(t.bit_length()+2*n))*255*t
    assert cost<11**(j-2)
    print('g',g,'sign',sign,'orders',ds,'depth',r,'11-depth',j-1,
          'charge upper bound < 2^(-%d)'%((11**(j-2)//cost).bit_length()-1))

for j in range(512,570):
    u,v=short(j),short(j+1)
    if det(u,v):
        break
else:
    raise AssertionError('no change in sampled interval')
for sign in [1,-1]:
    test(15,sign,4,j,u,v)
    test(35,sign,5,j,u,v)
