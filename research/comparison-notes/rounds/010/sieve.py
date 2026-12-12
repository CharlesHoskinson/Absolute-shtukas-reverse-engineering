"""Find certified prime divisors of R using only modular exponentiation."""
from pathlib import Path
B=1000000
primes=bytearray(b'\1')*B
primes[0:2]=bytes(2)
for p in range(2,1001):
    if primes[p]:
        primes[p*p::p]=bytes((B-1-p*p)//p+1)
for line in Path('rounds/009/tune.txt').read_text().splitlines():
    j,q,n,m=map(int,line.split()[1:8:2])
    if j<4: continue
    divisors=[p for p in range(5,B,2) if primes[p] and pow(2,m,p)==pow(3,n,p)]
    print(j,n,m,*divisors)
