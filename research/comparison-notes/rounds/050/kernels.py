"""Deduced abelian kernel types. The inputs are stated in Kernels.md."""
from collections import Counter
from itertools import product
def rows(n,bit):
 if n==1:return [(1,0,0),(0,1,0),(0,0,1)]
 if n==2:return [(2,0,0),(0,2,0),(0,0,2),(0,1,1)]
 if n==3:return [(4,0,0),(0,4,0),(0,0,4),(0,2,2)]
 if n==4:return [(4,0,0),(0,4,0),(0,0,4)]
 if n==5:return [(4,0,0),(0,8,0),(0,0,4)]
 if n==6:return [(4,0,0),(0,8,0),(0,0,8)]
 if n in [7,8]:
    s=2**(n-4)
    return [(4,0,0),(0,s,s),(0,0,2*s)]
 return [(4,0,0),(0,32,0),(0,0,2**(n-3-bit))]
def size(n,bit,cols):
 from math import gcd
 from itertools import combinations
 from sympy import Matrix
 q=2**n
 a=rows(n,bit)+[tuple(int(i==j)*q for i in range(3)) for j in range(cols)]
 k=gcd(*(int(Matrix([r[:cols] for r in rs]).det()) for rs in combinations(a,cols)))
 assert k>0 and k&-k==k
 return n*cols-(k.bit_length()-1)
def total(n):return 2*n+5+sum(min(n,j) for j in [1]*20+[2]*4+[3]*2+[5,7])
def profile(bit,cols):
 vals=[0]+[total(n)-size(n,bit,cols) for n in range(1,14)]
 jumps=[b-a for a,b in zip(vals,vals[1:])]
 assert all(a>=b for a,b in zip(jumps,jumps[1:])) and jumps[-1]==0
 factors={2**i:a-b for i,(a,b) in enumerate(zip(jumps,jumps[1:]),1) if a>b}
 assert sum((k.bit_length()-1)*v for k,v in factors.items())==vals[-1]
 print('epsilon',bit,'marks',cols,'log counts',vals[1:11],'factors',factors)
 return vals
for bit in [0,1]:
 two=profile(bit,2);three=profile(bit,3)
 assert two[9]==58 and three[9]==55-bit
 assert (size(9,bit,3)-size(9,bit,2))==3+bit
# Exhaust all normalized coordinates at level nine with two zeros.
for bit in [0,1]:
 vals=set(range(0,512,2**(6-bit)))
 assert (32 in vals)==bool(bit)
 print('epsilon',bit,'Z values mod 512',sorted(vals))
# Any trace input z and coefficient tau of the asserted parities.
count=0
for a,b,c in product(range(1,16,2),range(1,16,2),range(0,16,2)):
 unit=(b-c*a)%16
 inv=pow(unit,-1,16)
 assert inv*(32*b-32*a*c)%512==32
 count+=1
print('odd X, odd Zc, even tau combinations',count)
