"""Certify two members by exponent arithmetic. Only the smaller one constructs the gaps."""
from math import gcd,isqrt,prod
from fractions import Fraction as F

def mul(v,w,P):
    a,b=v
    c,d=w
    x,y=a*c+2*b*d,a*d+b*c
    return (x%P,y%P) if P else (x,y)

def power(v,n,P):
    z=1,0
    if n<0:v,n=(v[0],-v[1]),-n
    while n:
        if n%2:z=mul(z,v,P)
        v=mul(v,v,P)
        n//=2
    return z

def coeff(x,y,P=None):
    # Negative powers use conjugation, which preserves the zero test at 5.
    return mul(power((3,2),x,P),power((3,1),16*y,P),P)

def dot(v,w):return sum(a*b for a,b in zip(v,w))
def det(v,w):return v[0]*w[1]-v[1]*w[0]
def sub(v,w,c):return tuple(a-c*b for a,b in zip(v,w))
def short(D,c):
    v,w=(D,0),(c,1)
    while True:
        if dot(w,w)<dot(v,v):v,w=w,v
        if 2*abs(dot(v,w))<=dot(v,v):break
        w=sub(w,v,round(F(dot(v,w),dot(v,v))))
    assert abs(det(v,w))==D and dot(v,v)<=2*D
    return v

def changes():
    prev=None
    for j in range(1,170):
        P=5**j
        D=3*5**(j-1)
        c,=[i for i in (range(3) if j==1 else (c+u*(D//5) for u in range(5))) if coeff(i,1,P)[1]==0]
        v=short(D,c)
        assert coeff(*v,P)[1]==0 and coeff(D,0,P)[1]==0
        if prev and det(prev,v):
            assert det(prev,v)%(D//5)==0
            yield j-1,D//5,prev,v
        prev=v

def sample(row,g,large):
    j,D,v,w=row
    q=5**(j-1)
    z=6*isqrt(D)
    t=(z-D,z)
    i=round(F(det(t,w),2*det(v,w)))
    l=round(F(det(v,t),2*det(v,w)))
    x,y=sub(sub((D,0),v,-2*i),w,-2*l)
    assert x%2 and D<=x*x<=121*D and D<=y*y<=121*D and min(x,y)>0
    assert g%2 and coeff(x,y,5*q)[1]==0 and coeff(x+1,y,5*q)[1]!=0
    m,n=g*x,16*g*y
    assert coeff(m,n//16,5*q)[1]==0
    assert coeff(m,n//16,4)[1]==2 and coeff(2*m,n//8,8)[1]==4
    assert pow(7,n,16)==1 and (m+n)>100
    print('j',j,'g',g,'x',x,'y',y)
    if large:
        # log H < 4(m+n), log H2 < 8(m+n)
        B=8*(m+n)+4
        assert (1<<90)*B<q
        print('Both charged ratios < 2^(-%d)'%((q//(B<<90)).bit_length()-1))
        return
    h,r=coeff(m,n//16)
    H,R,L=h*h,2*r*r,7**n
    assert L+R==H and gcd(h,r)==1 and r%(5*q)==0 and R%16==8
    a,b=coeff(2*m,n//8)
    assert (a,b)==(H+R,2*h*r) and a*a==L**2+2*b*b and gcd(a,h*r)==1
    assert (2*b*b)%64==32
    print('Direct low and high gap bit lengths',H.bit_length(),(a*a).bit_length())
    # Divisors of g=15, evaluated at the base point before powering.
    assert g==15
    r1=coeff(x,y)[1]
    r3,r5=(coeff(d*x,d*y)[1] for d in (3,5))
    parts=(r3//r1,r5//r1,(r*r1)//(r3*r5))
    assert r==r1*prod(parts)
    for d,c in zip((3,5,15),parts):
        assert c>d and c%2==1 and gcd(c,7)==1
        while gcd(c,d)>1:c//=gcd(c,d)
        for e in (1,3,5):
            if e<d and d%e==0:assert gcd(c,coeff(x*e,y*e)[1])==1
        assert c>1
    print('Cyclotomic factors and controls checked')
if __name__=='__main__':
    rows=changes()
    sample(next(row for row in rows if row[0]>=4),15,False)
    sample(next(row for row in rows if row[0]>=110),3*11*13*17,True)
