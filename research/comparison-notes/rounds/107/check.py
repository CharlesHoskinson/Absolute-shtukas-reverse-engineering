from check_absolute import cost,extend
from random import Random
rng=Random(107)
for b in [3,5,7,9]:
    for e in [2,3,4]:
        for m,r in [(1,1),(2,1),(1,2),(2,2),(3,1)]:
            for trial in range(5):
                C=[[tuple(rng.randrange(4) for _ in range(e)) for _ in range(r)] for _ in range(m)]
                def gain(j):
                    direct=trial==0 and e*b*m<=28
                    x=cost(2,3,0,e,0,C,j,direct)[1]
                    y=cost(2,3,0,b*e,0,extend(C,b),j,direct)[1]
                    return (x-y)*2**j*b*e
                one,total=gain(1),gain(2)
                high=(b-1)//2
                mid=(b+1)//2-(b+3)//4
                assert 0<=one<=high*r
                assert 0<=total-one<=2*r*high+min(m,2*r)*mid
                if b%4==1 or m<=r: assert total<=2*r*(b-1)
    print('Pure tower checks passed at relative index',b)
for b in range(1,500,2):
    h=sum(2*k>=b for k in range(b))
    t=sum(2*k<b<=4*k for k in range(b))
    assert 3*h+t<=2*(b-1)
    if b%4==1:assert 3*h+2*t==2*(b-1)
    else:assert 3*h+2*t==2*(b-1)+1
print('The unrestricted dimension estimate misses by one rank for b = 3 mod 4.')
