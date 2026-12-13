"""Replay the marked phase laws and transfer identities in Transfer.md."""
from itertools import product
def mul(M,N):
    return [[sum(x*y for x,y in zip(row,col))%16 for col in zip(*N)] for row in M]
def action(a,b,c,d):
    # det(g)^-1 Sym^4(g^-1) acting on rows
    k=pow(a*d-b*c,-5,16)
    cols=[]
    for n in range(5):
        p=[k]
        for i in range(4):
            x,y=(-b,a) if i<n else (d,-c)
            p=[(x*u+y*v)%16 for u,v in zip(p+[0],[0]+p)]
        cols.append(p)
    return list(zip(*cols))
def diff(v,M,w):
    delta=[(u-t)%16 for u,t in zip(mul([v],M)[0],w)]
    assert all(x%8==0 for x in delta)
    return tuple(x//8 for x in delta)
W=[[0,0,0,1,4],[0,-4,-4,1,4]]

def test(g,ell,m,j,S):
    a,b,c,d=g
    t=a*d-b*c
    A,B,C,E=c//2%2,b//2%2,t//2%2,t*t//8%2
    assert (j,B,A)==((d//4+E)%2,m%2,ell%2)
    u=-ell%4
    perm=[(t*l+u)%4 for l in range(4)]
    M=action(*g)
    for i in (0,1):
        q=perm[3-(i^A)]
        assert q%2==1-i
        delta=diff(W[i^A],M,W[i])
        assert delta==(0,0,int(q!=3-i),j^A^(i*B),B^C),(g,i,delta)
    for J in (j,j+2):
        odd=J if A else (m-J)%4
        even=(m-odd)%4
        weighted=t*(S-u*m)%4
        assert weighted%2==odd%2
        # s0+s2=even, s1+s3=odd, 2(s2+s3)=weighted-odd
        for s3 in range(4):
            s2=((weighted-odd)//2-s3)%2
            signs=[even-s2,odd-s3,s2,s3]
            U=sum(signs[perm.index(k)] for k in (3,2))%2
            assert (2*m*m-m+S+J-2*(U+B))%4==0,(g,J,m,S,U)
        T=(t-1)//2
        def neg(k):
            D=(k+T)%2
            return ((k+T-D)//2+C*D)%2
        R=(B+j*(B^j))%2 # omit the common -6020 term
        assert (R+neg(J)+neg(m-J)-m//2-B)%2==0
        assert (4*m+8*(R+neg(J)+neg(m-J))+4*m*m)%16==0
        for quartic in range(4):
            y2=-4*J+8*(U+B+quartic)
            y3=m+4*quartic+8*j*B
            assert (6*y2-16*J+4*y3-4*m*m-8*((3*m*m-m)//2+S))%32==0

def check():
    gens=[(1,0,2,1),(15,0,0,1),(5,0,0,1),(1,0,0,5),(1,2,0,1)]
    data=[(1,0,0,0),(2,0,0,0),(0,0,1,1),(0,0,0,0),(0,1,0,3)]
    phases={(1,0,0,1):(0,0,0,0)}
    queue=list(phases)
    for g in queue:
        a,b,c,d=g
        t=a*d-b*c
        ell,m,j,S=phases[g]
        test(g,ell,m,j,S)
        for (x,y,z,w),(l,n,k,s) in zip(gens,data):
            h=tuple(v%16 for v in (a*x+b*z,a*y+b*w,c*x+d*z,c*y+d*w))
            values=((ell+t*l)%4,(m+t*n)%4,(j+k+c//2*(y//2))%2,(S+s-t*ell*n)%4)
            if h not in phases:
                queue.append(h)
                phases[h]=values
            assert phases[h]==values
    assert len(phases)==2048
    assert {(c//4%2,(b//2+(a*d-b*c)//2)%2) for a,b,c,d in phases if c%4==0} == {(0,0),(0,1),(1,0),(1,1)}
    for P,j,E in product(range(2),repeat=3):
        a,b,B=j^E,P^E,P^j
        assert E^a^b^(a*b)^(B*E)==B^(j*P)
        assert B^(j*P)^j==B^(j*B)
    assert 215**2-645*9**2==-6020
    assert (1-2*3**2)*(-6020)*215==430**2*119
    print('Marked translation defects and transferred coordinate identities checked.')
    return phases

if __name__=='__main__':
    check()
