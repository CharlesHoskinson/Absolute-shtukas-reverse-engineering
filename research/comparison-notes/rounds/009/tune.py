"""Use a lifted discrete log and search near the limiting ray.
Float scores guide selection only. Verify the modular claims exactly."""
from math import log, gcd
c=3
for j in range(1,11):
    q=5**j
    c,=[c+4*(q//5)*a for a in range(5)
        if pow(2,c+4*(q//5)*a,5*q)==3]
    if j%2: continue
    def candidates():
        for n in range(q//10+1,q//5+1):
            m=n*c%(4*q)
            if m<5 or m>q: continue
            ell=log(16)+m*log(2)-n*log(3)
            if ell>log(16):
                yield abs(9*ell/q-1),n,m
    best=min(candidates(), default=None)
    if best is None: continue
    error,n,m=best
    assert (pow(2,m,5*q)-pow(3,n,5*q))%(5*q)==0
    assert (q-9)%8==0 and gcd(q,9)==1
    assert (1<<m)>3**n
    assert m>2*q.bit_length()
    print('j',j,'q',q,'n',n,'m',m,'normalized log error %.9g'%error)
