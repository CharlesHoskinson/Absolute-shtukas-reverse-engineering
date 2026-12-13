"""Descend the normal filtration of S4 to every subgroup and test the boundary."""
from itertools import permutations

identity = tuple(range(4))
G = frozenset(permutations(identity))

def product(a, b):
    return tuple(a[i] for i in b)

def join(H, K):
    S = H | K
    while True:
        T = S | {product(x, y) for x in S for y in S}
        if T == S:
            return T
        S = T

def subgroups():
    pending = [frozenset([identity])]
    seen = set(pending)
    while pending:
        H = pending.pop()
        yield H
        for g in G - H:
            K = join(H, {g})
            if K not in seen:
                seen.add(K)
                pending.append(K)

def index(A, B):
    assert B <= A and len(A) % len(B) == 0
    return len(A) // len(B)

A = frozenset(g for g in G if sum(x > y for i,x in enumerate(g) for y in g[i+1:]) % 2 == 0)
V = frozenset(g for g in A if g == identity or all(i != x for i,x in enumerate(g)))
one = frozenset([identity])
chain = [G, A, V, one]
assert [len(x) for x in chain] == [24,12,4,1]
for N in chain:
    assert all({product(x,g) for x in N} == {product(g,x) for x in N} for g in G)
groups = list(subgroups())
assert len(groups) == 30
for H in groups:
    degree = 1
    for N,K in zip(chain,chain[1:]):
        step = index(join(H,N),join(H,K))
        assert step * index(H & N,H & K) == index(N,K)
        degree *= step
    assert degree == index(G,H)
H = frozenset([identity,(1,0,2,3)])
N = frozenset([identity,(0,2,1,3)])
assert index(join(H,N),H) == 3 and index(N,one) == 2
print("S4 normal filtration descends. Transposition control gives 3 from 2.")
