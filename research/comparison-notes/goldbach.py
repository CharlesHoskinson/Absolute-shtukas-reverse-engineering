"""Compare geometric support signatures with trial division."""
from math import isqrt, gcd, prod
from joint_check import primes

def isprime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))

def counts(limit):
    layers = [0]*(limit+1)
    for d in range(2,limit+1):
        for k in range(d,limit+1,d):
            layers[k]+=1
    assert all((layers[k]==1)==isprime(k) for k in range(limit+1))
    for n in range(4,limit+1,2):
        via_layers = [(a,n-a) for a in range(2,n//2+1)
                      if layers[a]==layers[n-a]==1]
        assert via_layers==[(a,n-a) for a in range(2,n//2+1)
                            if isprime(a) and isprime(n-a)]
        if n in (4,6,18,30,48,100):
            print(n,via_layers)
    for a,b in [(7,41),(13,35),(5,43)]:
        assert gcd(a,b)==1
        print(a,b,'R=',prod(primes(a*b*(a+b))),'layers=',layers[a],layers[b])
if __name__=='__main__':
    counts(1000)
