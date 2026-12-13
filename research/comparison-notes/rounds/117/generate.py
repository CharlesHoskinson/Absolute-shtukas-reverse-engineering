from flags import witness
from math import gcd
for n in range(2,65):
    for m in range(1,n//2+1):
        if gcd(n,m)>1:continue
        f=max(5,n*n//(m*(n-m))+1)
        proof=witness(n,m,f,1000000)
        assert proof is not None,(n,m)
        print(n,m,f,proof or '-',flush=True)
