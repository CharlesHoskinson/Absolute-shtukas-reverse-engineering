from itertools import product, combinations

def odd(rows):
    (a,b,c),(d,e,f),(g,h,i)=rows
    return (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))%2

places=(3,5,7,17,43)
expected={(3,p,q) if p<q else (3,q,p) for p in (5,43) for q in (7,17)}
count=0
for a,c,d,e in product(range(2),repeat=4):
    marks=((1,a,0),(0,1,0),(0,d,1))
    assert odd(marks)
    assert not odd((marks[0],(0,0,0),marks[2]))
    rows=dict(zip(places,((1,c,0),(0,1,0),(0,e,1),(0,e,1),(0,1,0))))
    for n in range(6):
        for S in combinations(places,n):
            actual=any(odd([rows[p] for p in T]) for T in combinations(S,3))
            assert actual==any(set(T)<=set(S) for T in expected)
            count+=1
print(count,'support tests, 16 missing-bit controls, minimal triples',sorted(expected))
