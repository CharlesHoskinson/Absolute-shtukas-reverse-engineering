"""Weight-four comparison in the quotient modulo t^26."""
def mul(x,y):
    z=[0]*26
    for i,u in enumerate(x):
        for j,v in enumerate(y[:26-i]):
            z[i+j]+=u*v
    return z
def add(*a):return [sum(z) for z in zip(*a)]
def scale(n,x):return [n*v for v in x]
def mono(i):return [int(j==i) for j in range(26)]
def power(x,n):
    y=mono(0)
    for _ in range(n):y=mul(y,x)
    return y
def reduce(x):
    y=x[:]
    for j in range(6):
        y[20+j]-=y[j]//5
    return [v%5 for v in y]
def test(a):
    l=mono(5)
    for _ in range(5):
        c=add(mono(0),scale(2,l),scale(2,power(l,2)),power(l,3))
        l=scale(pow(a,-1,25),mul(mono(5),power(c,4)))
        l=[v%25 for v in l]
    Z=add(mono(0),l)
    y=mono(0)
    for j in range(1,5):
        y[j]=l[5*j]%5
    rem=reduce(add(power(y,5),scale(-1,Z)))
    assert rem[21] and rem[25] and sum(bool(v) for v in rem)==2
    z=mul(mono(1),power(l,3))
    prod=mono(0)
    for k in range(1,5):
        factor=add(mono(0),scale(-1,mul(z,power(Z,k))))
        prod=mul(prod,power(factor,k**3))
    assert reduce(prod)==add(mono(0),mono(21))
    assert reduce(add(mul(Z,power(prod,rem[21])),scale(-1,power(y,5))))==scale(5-rem[25],mono(25))
    print(a%25,y[:5],rem[21],rem[25])
for a in [23**2,23**4,-23**2,-23**4]:test(a)
