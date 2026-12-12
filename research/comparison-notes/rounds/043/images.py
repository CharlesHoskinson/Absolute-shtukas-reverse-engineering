"""Exhaust the odd generator units after scaling away eta."""
from itertools import product
for n in (6,7,8):
    m=2**n
    inc=2**(n-5)
    scale=8 if n<8 else 16
    # X and Zc receive independent steps from F5.
    dx,dz=inc*8,inc*4
    want={(x,y) for x in range(0,m,scale) for y in range(0,m,scale)
          if n==6 or (x-y)%(2*scale)==0}
    for a,b in product(range(scale,dx,2*scale),range(scale,dz,2*scale)):
        got={(x+a*i,y+b*i) for x in range(0,m,dx) for y in range(0,m,dz) for i in range(dx//scale)}
        got={(x%m,y%m) for x,y in got}
        assert got==want
    assert all((32*u,32*v) in want for u,v in product(range(m//32),repeat=2))
    norm={y for x,y in want if x==0}
    raw={2*y%m for x,y in want if 8*x%m==0}
    assert len(norm)==8 and len(raw)==4
    print(n,'pairs',len(want),'normalized',len(norm),'original',len(raw))
