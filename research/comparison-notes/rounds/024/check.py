"""Integer tests on the node matrix and two progression constructions."""
from math import prod,isqrt,log
from collections import Counter
def val(z,p):
    if not z:return 10000
    m=0
    while z%p==0:
        m+=1
        z//=p
    return m

def inverse(n,p,Q):
    cells=[[pow(j,-i,Q)+(p**(p-2-i) if j==1 else 0) for j in range(1,n+1)]+[int(i==j) for j in range(n)] for i in range(n)]
    for i in range(n):
        j=next(j for j in range(i,n) if cells[j][i]%p)
        cells[i],cells[j]=cells[j],cells[i]
        a=pow(cells[i][i],-1,Q)
        pivot=cells[i]=[b*a%Q for b in cells[i]]
        for j in range(n):
            if j==i:continue
            a=cells[j][i]
            cells[j]=[(b-a*c)%Q for b,c in zip(cells[j],pivot)]
    return [row[n:] for row in cells]

def excess(n,p,d,Q,inv):
    x=[pow(d,-i,Q) for i in range(n)]
    raw=[sum(a*b for a,b in zip(row,x))%Q for row in inv]
    actual=min(n-j+val(c,p) for j,c in enumerate(raw,1))
    i=d%p
    r=val(d-i,p)
    expected=min(n-i,r) if i<=n else 0
    if i==1:
        l=p-1-n
        expected=min(n-1,l,r)
        if r==l:
            # Independent expression for the leading digit of the last coefficient
            z=pow(d,-1,Q)
            L=lambda j:prod((z-pow(m,-1,Q))*pow(pow(j,-1,Q)-pow(m,-1,Q),-1,Q)%Q for m in range(1,n+1) if m!=j)%Q
            D=lambda j:p**l*prod((1-p*pow(m,-1,Q))*pow(pow(j,-1,Q)-pow(m,-1,Q),-1,Q)%Q for m in range(1,n+1) if m!=j)%Q
            delta=int((L(n)*(1+D(1))-D(n)*L(1))%p**(r+1)==0)
            expected=min(n-1,r+delta)
    assert expected==actual,(n,p,d,expected,actual)
    return actual
gaps=Counter()
for p in (7,11,13,17,19,23,29,31,37):
    for k in range(4,min(p-2,17),2):
        M=k+1
        Q=p**(2*M+1)
        inv={n:inverse(n,p,Q) for n in (M-1,M)}
        for d in [i+p**r for i in range(1,p) for r in range(1,M+2)]+[1+j*p**(p-M) for j in range(1,p) if p-M<=M]:
            g=1+excess(M-1,p,d,Q,inv[M-1])-excess(M,p,d,Q,inv[M])
            assert 0<=g<=3
            gaps[g]+=1
            if (p,k,g)==(11,6,3):print('sharp case',p,k,d,(d-1)//11**4)
print('gap counts',gaps)
def survivors(D,l,e):
    q=l**(e+1)
    if D==l-1:r=1
    else:
        r=next(t for t in range(1,l) if (t**D-(t-2)**D)%l==0)
        a=l
        for _ in range(e):
            r=next(r+j*a for j in range(l) if ((r+j*a)**D-(r+j*a-2)**D)%(a*l)==0)
            a*=l
    r=(r+l**e)%q
    r+=q*((5-r)*pow(q,-1,450)%450)
    J=e*e
    M=q*450
    assert r%450==5 and val(r**D-(r-2)**D,l)==e
    flags=bytearray([1])*J
    for p in range(D+1,D*(2*M*J).bit_length()+1):
        if p==l or any(p%j==0 for j in range(2,isqrt(p)+1)):continue
        b=p**((p+D-1)//D)
        if b>2*M*J:continue
        for i in (0,2):
            start=((i-r)*pow(M,-1,b)-J)%b
            flags[start::b]=bytes(len(flags[start::b]))
    assert sum(flags)>0
    return sum(flags)
for D,l in [(5,11),(7,29),(9,19)]:
    print('progressions',D,[survivors(D,l,e) for e in (l,l*l)])
# Use high precision because the margin in log size is lost by binary64.
from decimal import Decimal as R, getcontext
getcontext().prec=70
for l in (101,251,1009,100003):
    D=R(l-1)
    for c in map(R,('0.5','1','2','4')):
        e=int(D**4/(c**5*R(l).ln()))-12
        logU=R(900).ln()+(e+1)*R(l).ln()+2*R(e).ln()
        assert c**5*logU < D**4 and 2/D+2*D*logU/R(2).ln()/e**2 < 1
print('16 scaling envelopes checked at 70 decimal digits')
assert pow(11,87847,49)==39 and pow(5,8,11)!=1 and pow(13,8,11)!=1
print('11-adic example witness and clearing checks passed')
