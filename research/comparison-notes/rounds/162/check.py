"""Tame relation for the two places over 17. Matrices use the IR3 convention."""
from itertools import product

TAU = (1, 0, 2, 1)
BACK = (1, 0, -2, 1)
ZERO = (0,)*5
BASIS = [tuple(n * (j == i) for j in range(5))
         for i, n in enumerate((1, 8, 8, 8, 2))]


def mul(g, h):
    a,b,c,d = g
    x,y,z,w = h
    return (a*x+b*z, a*y+b*w, c*x+d*z, c*y+d*w)


def action(g, vector):
    a,b,c,d = g
    result = [0]*5
    for j, value in enumerate(vector):
        column = [(a*d-b*c)*value]
        for x,y in [(a,c)]*(4-j) + [(b,d)]*j:
            column = [x*u+y*v for u,v in zip(column+[0], [0]+column)]
        result = [r+s for r,s in zip(result, column)]
    return result


def half(g, beta):
    w = action(g, beta)
    n = w[3]-beta[3]+4*(w[4]-beta[4])
    assert n % 16 == 0
    return n//16 % 16


def relation(F, I, bf, bi):
    power = (1,0,0,1)
    value = half(F, bi)
    for _ in range(17):
        value -= half(power, bi)
        power = mul(power, I)
    assert mul(F,I) == mul(power,F)
    return (value - half(power,bf)) % 16


def both(F, I, bf, bi):
    shift = (4,0,0,0,1)
    def change(g, beta):
        y = [b+u-v for b,u,v in zip(beta,action(g,shift),shift)]
        return mul(mul(BACK,g),TAU), action(BACK,y)
    f,x = change(F,bf)
    i,y = change(I,bi)
    return (relation(F,I,bf,bi) + relation(f,i,x,y)) % 16


# A210 W[3] section and translations as used by IR2.
STEPS = (2,4,4,1,1,1)
ROWS = ((8,0,0,0,24), (0,16,8,16,4), (4,0,8,0,0),
        (4,0,8,0,0), (8,0,0,0,8), (4,0,8,0,0))


def frobenius(k):
    delta = [u-v for u,v in zip(k,(28,0,0,0,0,0))]
    assert all(d % s == 0 for d,s in zip(delta,STEPS))
    factors = [d//s for d,s in zip(delta,STEPS)]
    return tuple((b+sum(x*y for x,y in zip(col,factors))) % 32
                 for b,col in zip((16,0,0,0,0),zip(*ROWS)))


def check():
    F = (17,0,0,1)
    for scale in (1,3):
        I = (1,2*scale,0,1)
        # The affine sum has zero linear dependence on the inertia value.
        assert all(both(F,I,ZERO,b) == both(F,I,ZERO,ZERO) for b in BASIS)
        assert all(relation(F,I,ZERO,b) == 0 for b in BASIS)
        for o in range(1,32,2):
            for offsets in product(range(2), repeat=6):
                k = [o*x+16*y for x,y in zip((14,0,8,1,5,11),offsets)]
                assert relation(F,I,frobenius(k),ZERO) in (0,8)
                assert both(F,I,frobenius(k),ZERO) == 8
    print('The combined tame relation above 17 is 8 modulo 16.')


if __name__ == '__main__':
    check()
