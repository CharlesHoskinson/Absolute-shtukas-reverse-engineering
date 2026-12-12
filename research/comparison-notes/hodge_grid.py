"""Independent integer-interval check of the grid and AHE14 size formula."""
from math import isqrt,gcd
from fractions import Fraction
from bisect import bisect_left
from itertools import islice
import sys,csv
P=10**50
def up(a,b):return -((-a)//b)
def atan(q):
    lo=hi=0
    for i in range(90):
        k=(2*i+1)*q**(2*i+1)
        v=(-1)**i*P
        lo+=v//k;hi+=up(v,k)
    return lo,hi+1 # next term positive below one unit
a,b=atan(5);c,d=atan(239);pi=(16*a-4*d,16*b-4*c)
def integrals(l,h):
    # AGM limits bound K. Accumulate the gap series for 1-E/K.
    a=A=P;b=isqrt(P*P*(h-l)//h);B=b+1
    g=P*l//(2*h);G=up(P*l,2*h)
    for i in range(10):
        lo=max(0,a-B);hi=A-b
        g+=(lo**2<<i)//(4*P);G+=up(hi**2<<i,4*P)
        a,A,b,B=(a+b)//2,up(A+B,2),isqrt(a*b),isqrt(A*B)+1
    G+=up((A-b)**2<<10,2*P) # sum dominated by geometric tail
    return b,A,g,G
def norm(l,h,j,D):
    b,A,g,G=integrals(l,h);e,F,_,_=integrals(h-l,h)
    m=g*D-P*j;M=G*D-P*j
    # 1 + pi*(g-j/D)/(AGM(t)*AGM(1-t))
    lo=P+min(pi[0]*m*P//(A*F*D),pi[1]*m*P//(b*e*D))
    hi=P+max(up(pi[0]*M*P,A*F*D),up(pi[1]*M*P,b*e*D))
    return max(0,lo,-hi),max(-lo,hi)
def run(X):
    f=[1]*(X+1)
    for p in range(3,X+1,2):
        if f[p]==1:
            for i in range(p,X+1,p): f[i]*=p
    for i in range(2,X+1,2): f[i]*=0 if i%16 else 4 if i%32 else 8
    left=sorted((f[i],i) for i in range(1,X//2+1) if f[i])
    count=0;rows=[];mins=[]
    for h in range(3,X+1):
        if not f[h]:continue
        D=h//f[h]
        if D<2:continue
        for u,l in islice(left,bisect_left(left,(D,))):
            if 2*l>h:continue
            v=f[h-l]
            if not v or u+v>D or gcd(l,h)>1:continue
            count+=1
            start=u*((D*pow(u,-1,v))%v or v)
            local=[]
            for j in range(start,D,u*v):
                lo,hi=norm(l,h,j,D)
                assert lo>0 and (hi<P or lo>P)
                row=(lo,hi,h,l,h-l,j,D)
                rows.append(row);local.append(row)
            if local:mins.append(min(local))
    mins.sort()
    print('height,necessary,interior,lifts,subunit',X,count,len(mins),len(rows),sum(z[1]<P for z in mins))
    z=mins[0];assert z[1]<mins[1][0]
    print('minimum',z[3],z[4],z[2],Fraction(z[5],z[6]),'bounds times 10^12',z[0]//10**38,up(z[1],10**38))
    with open(f'hodge-grid-{X}.tsv','w') as out:
        w=csv.writer(out,delimiter='\t');w.writerow(['lo_times_10^50','hi_times_10^50','H','L','R','j','D']);w.writerows(sorted(rows))
if __name__=='__main__':run(int(sys.argv[1]))
