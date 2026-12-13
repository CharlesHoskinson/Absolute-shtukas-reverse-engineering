"""Run with Python 3 and PARI/GP. All bounds use outward integer rounding."""
from fractions import Fraction as Q
from math import gcd, prod, isqrt
from subprocess import run

def primes(ps):
    job='print(prod(i=1,'+str(len(ps))+',isprime('+str(ps)+'[i])))\n'
    q=run(['gp','-q','-f'],input=job,text=True,capture_output=True,check=True)
    assert not q.stderr and q.stdout.strip()=='1',(q.stdout,q.stderr)

def up(a,b):
    return -(-a//b)

P=10**800

def atan(q):
    lo=hi=0
    for i in range(600):
        den=(2*i+1)*q**(2*i+1)
        v=(-1)**i*P
        lo+=v//den
        hi+=up(v,den)
    assert 1201*q**1201>P
    return lo,hi+1

a,b=atan(5)
c,d=atan(239)
pi=(16*a-4*d,16*b-4*c)

def agm(l,h):
    a=A=P
    b=isqrt(P*P*(h-l)//h)
    B=b+1
    g=P*l//(2*h)
    G=up(P*l,2*h)
    for i in range(24):
        g+=((max(0,a-B)**2)<<i)//(4*P)
        G+=up((A-b)**2<<i,4*P)
        a,A,b,B=(a+b)//2,up(A+B,2),isqrt(a*b),isqrt(A*B)+1
    G+=up((A-b)**2<<24,2*P)
    assert 0<b<=A
    return b,A,g,G

def certify(l,h,u,M):
    a,A,g,G=agm(l,h)
    b,B,_,_=agm(h-l,h)
    # f=g+1/area, area=4KKc/pi
    low=Q(pi[0]*P,A*B)
    high=Q(pi[1]*P,a*b)
    lo=(Q(g,P)+1/high)*h
    hi=(Q(G,P)+1/low)*h
    assert u-Q(M,4)<lo<=hi<u+Q(M,4)
    assert u<lo or hi<u
    if h==original_height: assert u<lo
    else: assert hi<u
    size=(low*min(abs(lo-u),abs(hi-u))/h,high*max(abs(lo-u),abs(hi-u))/h)
    deficit=(Q(pi[0],P)*low*M/h,Q(pi[1],P)*high*M/h)
    return size,deficit

def report(msg,pair):
    lo,hi=pair
    print(msg,lo*10**12//1,up(hi.numerator*10**12,hi.denominator),'in units of 10^-12')

def cub(l,h,u):
    return 2*(3*u-l-h)*(3*u*u-2*(l+h)*u+l*h)-3*u*(u-l)*(u-h)

def quotient(x,y,r,u):
    a=2*r-x-y
    b=(r-x)*(r-y)
    m=2*(r-u)-a
    c4=16*(a*a+12*b)
    c6=-64*a**3+2304*a*b
    return c6-(12*m+8*a)*c4

def losses(l,h,u,ps):
    out=[]
    for x,y,r in ((0,l,h),(l,h,0),(0,h,l)):
        z=quotient(x,y,r,u)
        for p in ps:
            if p<5 or (y-x)%p:continue
            assert z%p==0
            assert gcd(z,p*p)==gcd(cub(l,h,u),p*p)
            if z%(p*p)==0:out.append(p)
    return sorted(out)

fx={17: 1, 241: 1, 1153: 1, 4481: 1, 5521: 1, 37633: 1, 2304961: 1, 1535466241: 1, 26666347681: 1, 722405411281: 1, 1774998973441: 1, 6242009734801: 1, 62811654210817: 1, 112156089525497064099671567699521: 1, 1245853636565255979087989134833281: 1}
fy={2: 2, 3: 2, 5: 2, 7: 2, 11: 1, 13: 2, 19: 1, 29: 1, 31: 2, 41: 1, 59: 1, 71: 1, 83: 1, 113: 1, 139: 1, 239: 1, 251: 1, 269: 1, 281: 1, 337: 1, 419: 1, 601: 1, 2281: 1, 3361: 1, 4663: 1, 5881: 1, 6299: 1, 45697: 1, 70139: 1, 75937: 1, 2118059: 1, 17934071: 1, 1800193921: 1, 122055179819: 1, 602905829188321: 1, 1198389507585049921: 1, 2836044823096181761: 1}
ps=sorted(set(fx)|set(fy))
primes(ps)
x,y=1,0
for _ in range(210):
    x,y=3*x+4*y,2*x+3*y
assert x*x-2*y*y==1
assert all(k>0 for f in (fx,fy) for k in f.values())
assert [x,y]==[prod(p**k for p,k in f.items()) for f in (fx,fy)]
H=x*x
M=4*prod(ps)
original_height=H
j=29881
u=H-j*M
assert H%64==33 and (H-u)%M==0 and 0<u<H
s,d=certify(1,H,u,M)
report('Pell minimum',s)
report('Pell conductor ratio',d)
assert s[1]<Q(3,1000) and d[1]<Q(8,100)
assert gcd(j,M)==1 and losses(1,H,u,ps)==[]
assert (1-u)%16==8 and (1-u-M)%16==0
assert losses(1,H,u+M,ps)==[5,83]
assert all((H-1)%p==0 for p in (5,83))
for q in range(j-20,j+21):
    assert losses(1,H,H-q*M,ps)==[p for p in ps if p>=5 and q%p==0]

# Doubling the Pell index.
px=[577, 97, 13729, 188801, 9393281, 209441, 11276410240481, 201121, 15638200177058824801, 673, 4413697, 1877796558443960751703394401, 3556001, 4215588112862583521, 2075448041418738524988251353854483962729774904961, 1488481, 10177467048984481, 63896908046231590034875250241479227489560185141042937657704491997185036418545150552009977507708094691047984361527014157954561]
primes(px)
x,y=x*x+2*y*y,2*x*y
assert x*x-2*y*y==1 and x==prod(px)
assert len(set(px))==len(px) and not set(px).intersection(ps)
ps=sorted(ps+px)
M=4*prod(ps)
H=x*x
j=59802
u=H-j*M
assert H%256==129 and (1-u)%16==0 and 0<u<H
assert gcd(j,M)==6 and losses(1,H,u,ps)==[]
s,d=certify(1,H,u,M)
report('Doubled Pell minimum',s)
report('Doubled Pell conductor ratio',d)
assert s[1]<Q(2,1000) and d[1]<Q(8,100)

for a,b,r in ((0,1,H),(1,H,0),(0,H,1)):
    z=quotient(a,b,r,u)
    assert all(z%p==0 and z%(p*p)!=0 for p in ps if p>=5)
assert gcd(H-j*M-1,16)==16
print('All three transported minima have residue valuation one at every bad prime above three.')
