from trace import *
from solve import allsol,sol,c5,c17,m5,m17,rows
from itertools import product
def word(p):
    G,K,ori,v,k=coords(p)
    a,c0=powpair(G[0],K[0],v)
    b,d0=powpair(G[1],K[1],k)
    return mul(a,b,128),(c0+det(a,32)*d0)%32
g,k=word(7);f,l=word(43)
q=mul(g,f,64)
assert q==(1,0,40,21)
assert tuple(k)==(8,10,7,1,5,7) and tuple(l)==(17,6,7,3,11,9)
def offset(k,l):
    b=(k+det(g,32)*l)%32
    o=bit(ell(g,k)+sym(g,128)@ell(f,l)-ell(q,b))
    return o,bit(ell(q,b)-vee(q,b))
assert offset(k,l)==(0,1)
# All six independent one-step root offsets at both primes, jointly.
def shifts(p):
    return [((p-1)*np.array(bits)*[2,8,8,1,1,1],bits[0]^bits[2]^bits[3]) for bits in product(range(2),repeat=6)]
for (x,u),(y,v) in product(shifts(7),shifts(43)):
    assert offset((k+x)%32,(l+y)%32)==(0,1^u^v)
print('4096 paired root shifts verified')
for mask in allsol:
    assert all((mask&a).bit_count()%2==b for a,b in rows)
    D,Z=bridge(mask)
    x=local(7,D,Z);y=local(43,D,Z)
    s5=c5^((mask&m5).bit_count()%2);s17=c17^((mask&m17).bit_count()%2)
    o,j=offset(k,l)
    pair=x^y^o^j
    digit=1^pair^s5^s17
    print('mask',hex(mask),'eps',x,y,'h5 h17 pair',s5,s17,pair,'digit',digit,flush=True)
    assert digit==0
    if mask==sol:
        assert (x,y,s5,s17)==(0,1,0,1)
        for p,t0 in ((7,x),(43,y)):
            for i0 in range(1,8):
                assert local(p,D,Z,i0)==t0^(i0.bit_count()%2)
            assert local(p,D,-Z,7)==t0
print('sixteen corrections and two sign conventions agree')
