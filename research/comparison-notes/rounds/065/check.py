from itertools import product
def mul(a,b):
    return [[sum(i*j for i,j in zip(r,s)) for s in zip(*b)] for r in a]
L=[[5,0,0],[-1,5,0],[0,-1,1]]
R=[[25,0,0],[-10,5,0],[1,-1,5]]
for b,c,e in product(range(5),repeat=3):
    A=[[1,0,0],[b,2,0],[c,e,3]]
    N=[[5,0,0],[5*b-3,2,0],[25*c-10*e+5*b,5*e-1,15]]
    assert mul(L,N)==mul(A,R)
    assert (N[1][0]*N[2][1]-2*N[2][0])%5==3
    for q in (5,25):
        ker={(x,y,z) for x in range(0,q,q//5) for y,z in product(range(q),repeat=2)
             if ((5*b-3)*x+2*y)%q==0 and (N[2][0]*x+N[2][1]*y+15*z)%q==0}
        assert ker=={(10*t%q,15*t%q,t) for t in range(q)}
    assert mul(N,[[10],[15],[1]])==[[50],[50*b],[250*c-25*e+50*b]]
    N[2][1]=5*e
    assert mul(L,N)!=mul(A,R)
print('125 matrix samples, both kernels enumerated, dropped term detected in every case')
for M in (5,25,125,625):
    gaps=[j for j in range(3*M) if not any((j-k*M)%2==0 for k in range(j//M+1))]
    assert gaps==list(range(1,M,2))
print('Conductor exponents M-1 through M=625')
