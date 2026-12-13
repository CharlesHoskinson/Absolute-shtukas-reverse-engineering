"""Enumerate necessary rational normal forms for degree five with one incompatible point."""
from sympy import symbols, Poly, diff, cancel, expand, factor, resultant, discriminant, QQ, gcd
from pathlib import Path
x,a,b=symbols('x a b')
def poly(f):return Poly(f,x,domain=QQ)
def parts(f):
    p=poly(f)
    return p.sqf_part().degree()
def roots(f,v):
    p=Poly(f,v,domain=QQ)
    assert not p.is_zero
    return sorted(p.ground_roots())
seen=set()
def keep(F,G,r,s):
    F,G=expand(F),expand(G)
    H=expand(F-G)
    if not H or poly(H).degree()<1 or poly(F).gcd(poly(G)).degree():return
    if parts(H)!=r or parts(F)+parts(G)+r!=s:return
    if poly(G).degree()==5:
        A,B=F,-G
    else:
        A,B=F,-H
    C=expand(A+B)
    assert poly(C).degree()<5
    U=cancel(-C*A*diff(B,x)/(diff(A,x)*B-A*diff(B,x)))
    if not U.is_polynomial(x) or poly(U).degree()!=5:return
    P,Q,R=[poly(f).sqf_part().as_expr() for f in (A,B,C)]
    if any(not poly(f).rem(poly(g)).is_zero for f,g in ((U,P*R),(C-U,Q*R),(U-A,P*Q))):return
    seen.add((factor(A),factor(B),factor(U)))

def same(F,G,s):
    # Both quintics, with one unknown a. Third radical has degree three.
    H=expand(Poly(G,x).LC()*F-Poly(F,x).LC()*G)
    assert Poly(H,x).degree()<=4
    eq=Poly(H,x).nth(4)*discriminant(H,x)
    for v in roots(eq,a):
        f,g=F.subs(a,v),G.subs(a,v)
        if poly(g).degree()==5:keep(f,g*poly(f).LC()/poly(g).LC(),3,s)

def critical(F,G,s):
    W=diff(F,x)*G-F*diff(G,x)
    for T in (F,G):
        p=Poly(T,x)
        W=cancel(W/p.gcd(p.diff()).monic().as_expr())
    if s==7:W=cancel(W/x)
    W=cancel(W/Poly(W,x).LC())
    assert W.is_polynomial(x,a,b)
    return W

def unequal(F,G,r,s):
    # H=F-lambda*G is quintic. D is its repeated part.
    D=critical(F,G,s)
    assert Poly(D,x).degree()==5-r
    def rem(f):return Poly(f,x).rem(Poly(D,x)).as_expr()
    f,g=rem(F),rem(G)
    if r==4:
        assert not (F.free_symbols|G.free_symbols)-{x}
        choices=[0]
    else:
        eq=expand(f*diff(g,x)-g*diff(f,x))
        choices=roots(eq,a)
    for v in choices:
        ff,gg=F.subs(a,v),G.subs(a,v)
        if poly(ff).gcd(poly(gg)).degree() or poly(gg).degree()!=Poly(G,x).degree():continue
        den=poly(g.subs(a,v))
        if den.is_zero:continue
        k=poly(f.subs(a,v)).nth(den.degree())/den.LC()
        if k:keep(ff,k*gg,r,s)

def triple_two(i,j):
    F=x**i*(x-1)**(5-i)
    G=(x-a)**j*(x-b)**(5-j)
    H=expand(F-G)
    c4=H.coeff(x,4)
    sub=cancel((5-i-j*a)/(5-j))
    assert expand(c4.subs(b,sub))==0
    h=expand(H.subs(b,sub))
    for v in roots(h.coeff(x,3)*discriminant(h,x),a):
        keep(F,G.subs(b,sub).subs(a,v),2,6)
    # Degree four: clear via pseudo-remainder, remove inadmissible factors.
    W=cancel((diff(F,x)*G-F*diff(G,x))/(x**(i-1)*(x-1)**(4-i)*(x-a)**(j-1)*(x-b)**(4-j)))
    assert Poly(W,x).degree()==2 and expand(W.coeff(x,2))!=0
    r=Poly(H,x).prem(Poly(W,x)).as_expr()
    def strip(q):
        assert q!=0
        return prod(f for f,k in factor_list(q,a,b)[1] if not cancel((a*b*(a-1)*(b-1)*(a-b)*c4)/f).is_polynomial(a,b))
    p,q=[strip(r.coeff(x,k)) for k in (0,1)]
    for v in roots(resultant(p,q,b),a):
        eq=gcd(p.subs(a,v),q.subs(a,v))
        for t in roots(eq,b):
            if c4.subs({a:v,b:t}):keep(F,G.subs({a:v,b:t}),2,6)

from sympy import factor_list,prod
def classify():
    keep(x**5,(x-1)**5,4,6)
    for c in range(1,5):
        unequal(x**5,(x-1)**c,4,6)
        for i in (1,2):
            unequal(x**i*(x-1)**(5-i),(x-a)**c,3,6)
        for i in range(1,c//2+1):
            if i*2==c:
                unequal(x**5,(x*x+x+a)**i,3,6)
                for sign in (-1,1):
                    # Normalize a nonzero constant by a real square.
                    unequal(x**5,(x*x+sign)**i,3,6)
            else:unequal(x**5,(x-1)**i*(x-a)**(c-i),3,6)
    for i in (1,2):
        same(x**5,(x-1)**i*(x-a)**(5-i),6)
        for j in (1,2):triple_two(i,j)
    for i in (1,2):
        F=(1+(5-i)*x)**i*(1-i*x)**(5-i)
        for c in range(2,6):
            for j in range(1,c//2+1):
                G=(a+x*x)**j if 2*j==c else (a+(c-j)*x)**j*(a-j*x)**(c-j)
                if c==5:same(F,G,7)
                else:unequal(F,G,3,7)
    return sorted(seen,key=str)
if __name__=='__main__':
    for row in classify():print(row)
