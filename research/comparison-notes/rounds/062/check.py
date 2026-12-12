"""Check finite scalar inputs only. No syntomic or field oracle."""
from fractions import Fraction as Q
from math import gcd
from itertools import permutations

def cross(c,b):
    assert c!=b and c%5 and b%5
    return max(c,5*c-4*b)

def adjoin(values,k):
    b=values[k]
    return {key:cross(c,b) for key,c in values.items() if key!=k}

# Work with integer depths, directly comparing the errors in the fifth power.
def trial(e,m,s):
    assert m!=s and m%5 and s%5
    a=next(i for i in range(1,5) if (s*i-m)%5==0)
    assert a and 5*e+5*m>5*e+m
    level=min(5*e+m,5*m+5*e-4*s)
    assert level%5 and level<25*e//4
    assert 25*e//4-level==cross(5*e//4-m,5*e//4-s)
count=0
for e in [4,20,100]:
    for m,s in permutations(range(1,e*5//4),2):
        if m%5 and s%5:
            trial(e,m,s)
            count+=1
print('distinct error races',count)
R,D=[cross(25-(4*d+15),1) for d in [1,2]]
H=25-8
Z=cross(4,1)
r=125-4
assert (R,D,H,Z,r)==(26,6,17,16,121)
for order in permutations('rHZ'):
    values=dict(R=R,D=D,H=H,Z=Z,r=r)
    for k in order:
        values=adjoin(values,k)
    assert values==dict(R=246,D=6)
print('all six L2 paths',values)
v=dict(R=R,D=D,H=H,Z=Z,r=r)
v=adjoin(v,'Z')
assert v==dict(R=66,D=6,H=21,r=541)
v=adjoin(v,'H')
assert v['r']==2621
Z3=24
for b in (1,cross(25-16,1),21):
    Z3=cross(Z3,b)
assert Z3==1996
for n in range(1,25):
    M=5**n
    q=Q(1)
    for _ in range(n):
        assert 1+2*q/5>Q(5,4)
        q=1+q/5
    assert q==Q(5,4)-Q(1,4*M)
    e=4*5**(3*n-1)
    assert e*(Q(5,4)-q)==5**(2*n-1)
    first=25*M-4
    second=cross(first,16)
    third=cross(second,21)
    assert first>=121 and second>=541 and third>Z3
    if n<=3:print('n',n,'norm threshold',e*q,'r gaps',first,second,third)
assert 15625-D-15500==119
assert 5<D<125<246<625
# Product of all unit evaluations via determinant in Z[Z]/(Z^M-a).
# Independent fraction-free elimination with row pivoting.
def det(A):
    d=sign=1
    for k in range(len(A)-1):
        if A[k][k]==0:
            i=next(i for i in range(k+1,len(A)) if A[i][k])
            A[k],A[i]=A[i],A[k]
            sign=-sign
        pivot=A[k][k]
        for i in range(k+1,len(A)):
            for j in range(k+1,len(A)):
                v=pivot*A[i][j]-A[i][k]*A[k][j]
                assert v%d==0
                A[i][j]=v//d
        d=pivot
    return sign*A[-1][-1]
num=bad=0
for M in [5,25]:
    for k in range(1,2*M+1):
        for a,c in [(5,1),(-5,2),(115,-3),(-115,5)]:
            A=[[int(i==j) for j in range(M)] for i in range(M)]
            for j in range(M):
                h,i=divmod(k+j,M)
                A[i][j]+=c*a**h
            g=gcd(k,M)
            value=det(A)
            assert value==(1+c**(M//g)*a**(k//g))**g
            bad+=value!=1+c**M*a**k
            num+=1
print('norm determinants',num,'omitting gcd detected',bad)
assert bad==48
assert (5*6-4*1,5*2-4*1)==(26,6)
assert cross(26,16)!=26
print('constant gap control detected; no equality cases used')
