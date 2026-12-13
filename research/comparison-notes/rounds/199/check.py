"""Physical grid and polynomial certificates. Requires python-flint 0.9.0."""
from flint import arb,ctx,fmpz,fmpz_mat
from math import comb
from math import prod
def center(L,H):
    ctx.prec=H.bit_length()+100
    t=arb(L)/H
    ell=(16/t).log()
    err=t*t/(1-t)
    def pm(x):
        return (-x).union(x)
    A=1+t/4+pm(err)
    E=1-t/4+pm(err)
    C=ell+(ell-2)*t/4+pm(ell*err)
    F=H*(1-E/A+1/(A*C))
    assert F.rad()<arb(1)/4 and A*C>42000 and t<arb(1)/2
    return (F.mid()+arb(1)/2).floor().unique_fmpz()
def matrix(R,w,X,k,d):
    rows=[]
    for i in range(d):
        row=[fmpz(0)]*d
        if i<k:row[i]=R
        else:
            for j in range(k):row[j]=(comb(k,j)*pow(w,k-j,R))%R
            row[k]=1
            row=[fmpz(0)]*(i-k)+row[:d-(i-k)]
        rows.append([a*X**j for j,a in enumerate(row)])
    return fmpz_mat(rows)

def valid(P,R,w,k):
    return all(sum(P[i]*comb(i,j)*pow(-w,i-j,R)
                   for i in range(j,len(P)))%R==0 for j in range(k))

def obstruction(P):
    for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97):
        if all(sum(int(c%p)*x**i for i,c in enumerate(P))%p for x in range(p)):
            return p

def example():
    L,H=fmpz(3)**42076,fmpz(157)<<142527
    R=H-L
    assert 2**142534<R<H<2**142535
    z=center(L,H)
    factors=[5,7817,72937,706847,875267]
    assert all(fmpz(p).is_prime() for p in factors+[157])
    assert R%prod(factors)==0 and R%(5**9)==0
    M=8*157*3*prod(factors)
    u=L+9*(R//(5**8))
    assert u%(8*157*3)==0 and (H-u)%(8*157*prod(factors))==0
    r=(z-u)%M
    assert 42000*(min(r,M-r)-1)>2**95
    print('Every lift has S > 2^95/H. Residue of the rounded center minus u:',r,flush=True)
    X=fmpz(1)<<1425
    assert 42000*(X-1)>2**1426 and X**100*2**35>H
    k,d=5,12
    C=matrix(R,z-L,X,k,d).lll()
    for i in range(d):
        P=[C[i,j]//(X**j) for j in range(d)]
        W=sum(abs(c)*X**j for j,c in enumerate(P))
        assert valid(P,R,z-L,k)
        if W<2**67230 and (p:=obstruction(P)):
            assert not valid([P[0]+1]+P[1:],R,z-L,k)
            print('No integer root by reduction modulo',p,'with weight bit length',W.bit_length())
            print('S < H^(-99/100) requires a sixth power D^6 dividing R with D > 2^12550.')
            return
    raise AssertionError('No certificate found')

def controls():
    # k=2 and R=45. The congruence holds even though 45 does not divide 15.
    assert valid([0,0,1],45,0,2) and not valid([0,1],45,0,2)
    assert 15%45 and 15**2%45==0
    assert not obstruction([0,0,1])
    # A high valuation must be truncated to the available depth.
    assert 3**2%27!=0 and (3**2)%9==0
    # Full check of the translated basis and divisibility on a small grid.
    R,w,X,k,d=3**4*5**2*7,13,9,2,5
    B=matrix(fmpz(R),fmpz(w),fmpz(X),k,d)
    assert abs(B.det())==R**k*X**(d*(d-1)//2)
    for i in range(d):
        P=[B[i,j]//X**j for j in range(d)]
        assert valid(P,R,w,k)
        for h in range(-10,11):
            x=3*5*7*h-w
            assert sum(c*x**j for j,c in enumerate(P))%(9*25*7)==0
if __name__=='__main__':
    controls()
    example()
