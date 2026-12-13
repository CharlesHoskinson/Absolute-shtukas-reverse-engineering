"""Use the CP-IR02 directory containing both helpers."""

import sys
from itertools import product

assert len(sys.argv) == 2
sys.path.insert(0, sys.argv[1])
import check_quadratic as e
from fractions import Fraction as Q


def mul(g, h):
    a, b, c, d = g
    x, y, z, w = h
    return a * x + b * z, a * y + b * w, c * x + d * z, c * y + d * w


def U(a):
    return (1, a, 0, 1)


def L(a):
    return (1, 0, a, 1)


def D(a):
    return (a, 0, 0, Q(1, a))


assert mul(U(2), L(4)) == mul(mul(L(Q(4, 9)), D(9)), U(Q(2, 9)))
assert mul(mul(D(5), U(2)), D(Q(1, 5))) == U(50)
assert mul(mul(D(5), L(4)), D(Q(1, 5))) == L(Q(4, 25))
assert (50 - 2) % 32 == 16 and (4 - 4 * pow(25, -1, 64)) % 64 == 32
n = e.witness_normal_forms()
for bits in product(range(2), repeat=5):
    phase = [16 * bits[0], 16, *[16 * x for x in bits[1:]]]
    b = e.beta_value(e.IDENTITY, phase, n)
    assert b == (16 * bits[1], 0, 0, 0, 16), b
g = U(2)
r = e.primal_rows(g)
t = tuple((x + 4 * y - z) // 8 for x, y, z in zip(r[3], r[4], (0, 0, 0, 1, 4)))
assert t == (0, 0, 0, 0, 1)
assert tuple(e.dot(row, b) % 32 for row in r) == b
assert e.dot(t, b) % 32 == 16
print("The lifts commute on the witness. The scalar commutator is 16 modulo 32.")

import check_primitive as cp

# Mixed pairs for the new lift. The beta input on the kernel depends
# only on kappa_16(mu)/8 and kappa_16(nu)/8.
for a,x,m,d,f,j in product(range(4),range(2),range(4),range(4),range(4),range(4)):
    v=e.beta_value(e.IDENTITY,(8*a,16*x,8*m,8*d,8*f,8*j),n)
    assert v==(8*m%32,0,16*m%32,0,16*x)
print("Kernel witness values checked.")

# Check the high bit of the signed logarithm on the entire mod-16 image.
def log(g):
    a=g[0]%16
    return next(j for j in range(4) if a in (5**j%16,-5**j%16))

image={tuple(x%16 for x in g) for g in n if g[2]%4==0}
logs={g:log(g) for g in image}
for g in image:
    for h in image:
        gh=e.matrix_product(g,h,16)
        assert (logs[gh]-logs[g]-logs[h]-2*(g[1]//2)*(h[2]//4))%4==0
print("Signed logarithm product law checked.")

# Contraction row and beta_4 twisted projection on the witness lattice.
for g in n:
    if g[2]%4:continue
    a,b,cc,d=g
    B,C,A=b//2%2,(e.determinant(g)-1)//2%2,cc//4%2
    rows=e.primal_rows(g)
    t=tuple((x+4*y-z)//8 for x,y,z in zip(rows[3],rows[4],(0,0,0,1,4)))
    assert t[0]%4==0 and t[2]%2==A and t[4]%2==B^C
    assert all((r-y)*v%32==0 for r,y,v in zip(rows[4],(0,0,0,0,e.determinant(g)),(1,8,8,8,2)))
print("Mixed contraction and twisted fourth coordinate checked.")

# Pairs in the kernel, using the complete integer coefficient table.
E=cp.E
mu=cp.rational_vector(Q(119,215))
nu=cp.add(cp.scale(6,E[1]),cp.scale(4,E[3]),cp.scale(-1,E[7]))
def terms():
    for i,j,w in cp.X_TERMS:
        yield w,E[i],E[j]
        yield w,E[j],E[i]
    for a,(s,i,j) in cp.STEINBERG_TERMS:
        if a=="u":v,b=E[7],cp.add(mu,cp.scale(-1,E[8]))
        elif a=="r":v,b=cp.add(E[0],E[7]),E[8]
        else:v,b=cp.rational_vector(a),cp.rational_vector(1-a)
        yield s,v,b
        yield i,cp.scale(-1,v),cp.add(E[0],b,cp.scale(-1,v))
        yield j,cp.scale(-1,b),cp.add(E[0],v,cp.scale(-1,b))
T=[[0]*9 for _ in E]
for w,v,b in terms():cp.add_tensor(T,w,v,b)
for i,j in product(range(9),repeat=2):
    assert (T[i][j]-mu[i]*nu[j]-E[8][i]*E[0][j])%2==0

def dp(g,h):
    return -2*sum(a*e.dot(row,h) for a,row in zip(g,T))
bad=False
for B,C,A,Z,x,m,z in product(range(2),repeat=7):
    # Coordinates reduced by bilinearity. v has specified phases on
    # mu, -1, u and z. Kernel vector k has mu=8m, u=8x, z=8z.
    v=cp.add(cp.scale(C,E[0]),cp.scale(B,E[5]),cp.scale(A,E[7]),cp.scale(Z,E[8]))
    k=cp.add(cp.scale(8*m,E[5]),cp.scale(8*x,E[7]),cp.scale(8*z,E[8]))
    chi=1+2*C
    right=(16*((B+C)*x+A*m)+chi*dp(v,k)+(1-chi)*8*x)%32
    left=(dp(k,v)+(1-pow(chi,-1,32))*8*z)%32
    assert right==left==16*A*m
    bad |= right!=0
assert bad
print("Both mixed terms vanish after the top-digit correction. Omitting it fails.")
