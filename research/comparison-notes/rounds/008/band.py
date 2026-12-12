"""Rational CM separation. The certificate takes only L,H and effective moduli."""
from fractions import Fraction as F
from math import isqrt
from check import d
def bounds(l,h):
    if not 4*l<=h<=8*l:raise ValueError('outside [1/8,1/4]')
    t=F(l,h)
    K=l*l-6*l*h+h*h
    lo,hi=F(1,4),F(1,2)
    if F(149,1000)<=t<=F(1,5):
        hi=F(9,25)
        if K>0:lo=(F(1796,1000)+F(3,2)*(F(1715,10000)-t))/(F(5829,1000)-t)
        else:lo=F(7,25)
    return lo,hi

def lower(l,h):
    a,b,c=map(d,(l,h-l,h))
    M=a*b*c
    u=a*c*((h//c)*pow(a,-1,b)%b)
    K=l*l-6*l*h+h*h
    lo,hi=bounds(l,h)
    x=h*(4*u-h-l)+(lo+hi)*K/2
    period=4*M*h
    gap=min(x%period,(-x)%period)-(hi-lo)*abs(K)/2
    return max(F(0),gap)/ (4*h*h) # times pi

def agm_bounds(t):
    # Four updates, scale 10^10. Use 3.14 < pi < 22/7.
    S=10**10
    l=isqrt(t.numerator*S*S//t.denominator)
    a=A=S;b=l;B=l+1
    for _ in range(4):
        a,A,b,B=(a+b)//2,(A+B+1)//2,isqrt(a*b),isqrt(A*B)+1
    return F(b,S),F(A,S)
def verify_constants():
    left,right=F(17157,100000),F(17158,100000)
    assert left**2-6*left+1>0>right**2-6*right+1
    wlo=agm_bounds(left)[0]*agm_bounds(1-right)[0]*7/22
    whi=agm_bounds(right)[1]*agm_bounds(1-left)[1]*50/157
    assert F('.2049')<wlo<whi<F('.206')
    t=F('.149')
    assert agm_bounds(t)[0]*agm_bounds(1-t)[0]*7/22>F('.19')
    assert F('0.5')+(F('.1213')**2+F('.2049')**2)/(2*F('.1422'))>F('.699')
    assert F('0.5')+(F('.133')**2+F('.206')**2)/(2*F('.126'))<F('.75')
    assert F('.12')*F('.25')/F('.143')+(F('.656')*F('.12')**2+F('.414')*F('.19')**2)/(2*F('.143')**2)>F('.75')
    print('w(t0) bounds',wlo,whi)
if __name__=='__main__':
    import csv
    from pathlib import Path
    from collections import defaultdict
    verify_constants()
    cases=defaultdict(list)
    root=Path(__file__).resolve().parents[2]
    for row in list(csv.reader(open(root/'hodge-grid-4194304.tsv'),delimiter='\t'))[1:]:
        lo,hi,h,l,r,j,D=map(int,row)
        if 4*l<=h<=8*l:cases[l,h].append((lo,hi))
    vals=[]
    with open(Path(__file__).with_name('certificates.tsv'),'w') as out:
        print('L','H','numerator','denominator','lifts','subunit',sep='\t',file=out)
        for (l,h),rows in sorted(cases.items()):
            x=lower(l,h)
            assert x>0 and x*F(22,7)*10**50<min(rows)[0],(l,h,x)
            vals.append((x,l,h))
            print(l,h,x.numerator,x.denominator,len(rows),sum(b<10**50 for a,b in rows),sep='\t',file=out)
    print(len(vals),'positive certificates, minimum (multiply by pi)',min(vals))
    print('minimum distance in units of H^(-1/2), squared before pi',min((x*x*h,l,h) for x,l,h in vals))
