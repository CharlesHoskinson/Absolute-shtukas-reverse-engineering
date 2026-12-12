from cup import *
assert x==30464
def zbit(g):
    return ((nodes[g]&(x|(1<<30))).bit_count()%2)
def check_edges():
    for g in nodes:
        k,v,a=data(g)
        for h in gens:
            l,w,b=data(h)
            j=mul(g,h,32);m,u,_=data(j)
            d=(k+det(g,32)*l-m)%32
            err=(v+a@w-u-transw(d,[1,1,1]))%M
            A,Bb,C,D=[i//4%2 for i in g]
            a1,b1,c1,d1=[i//4%2 for i in h]
            adj=sum(i//32 for i in mul(g,h,64)[1:])
            assert (int(err[3])//64+zbit(g)+zbit(h)+zbit(j)+adj+A*(c1+d1)+Bb*c1)%2==0
        for t in np.eye(3,dtype=np.int64)*np.array([2,8,8]):
            v0=transw(t,[1,1,1])
            assert not np.any(((a-I)@v0)%M)
    print('16384 generator edges, 12288 translation checks')
check_edges()
for X in it.product(range(2),repeat=4):
    for Y in it.product(range(2),repeat=4):
        e,t,u,i=X
        f,s,v,j=Y
        assert (e*(j+v+f+f+j)+(t+e)*(j+v+f)+t*v+(t+i)*(f+j)+(e+i)*(f+j))%2==0
print('256 tensor checks')
