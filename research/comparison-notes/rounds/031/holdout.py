from good import *
from sympy import primerange,sqrt_mod
from itertools import product
def run_tests():
    checks=0;cases=0;votes=0
    for p in primerange(1300,5000):
        if any(pow(d,(p-1)//2,p)!=1 for d in [-1,1290,25585]):continue
        roots=[int(sqrt_mod(d,p)) for d in [-1,1290,25585]]
        # Exclude places with a nonunit representative.
        try:
            for ss in product((1,-1),repeat=3):
                row(p,*(x*y for x,y in zip(ss,roots)))
        except AssertionError:continue
        for ss in product((1,-1),repeat=3):
            u=(p,*(x*y for x,y in zip(ss,roots)))
            for a,b in equations(*u,twist=(13,8,12,5)):
                assert (a&0x731f).bit_count()%2==b
                votes+=(a&0x7310).bit_count()%2!=b
                checks+=1
        cases+=1
        print('prime',p,'eight embeddings checked',flush=True)
        if cases==16:break
    assert checks==384 and votes==0
    # 0x7310 also solves conjugation but fails the inertia tests.
    print('all conjugation checks',checks)
if __name__=='__main__':run_tests()
