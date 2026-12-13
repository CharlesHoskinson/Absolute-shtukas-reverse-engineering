"""Test the gap identities on ramified pullbacks of the IR30 cubic."""
from sympy import Poly, Rational, cancel, diff, symbols

x = symbols("x")
def order(q):
    return min(k for (k,), v in Poly(q, x).terms() if v)

for r in range(1, 7):
    z = x**r
    A, R = (1+z)**3, (1-z)**3
    D = A+R
    P = (1+z)/2
    T = A/D
    W = diff(A,x)*R-A*diff(R,x)
    assert cancel(diff(D,x)/D - (T-P)*W/(A*R)) == 0
    G = (A+R)/2 - 1
    assert order(G) == 2*r
    J = diff(A,x)*diff(R,x,2)-diff(R,x)*diff(A,x,2)
    assert order(J) == 3*r-3
    # A perturbation preserves the central value but loses compatibility at -1.
    assert cancel(diff(D,x)/D - (T-P-z)*W/(A*R)) != 0

# If the grid is dropped, a constant denominator with P=T defeats nonvanishing.
A = Rational(1,2) + x**3
R = 1-A
assert (A+R).expand() == 1
assert (diff(A,x)*diff(R,x,2)-diff(R,x)*diff(A,x,2)).expand() == 0
print("Gap identities, ramified orders and two failure controls checked.")
