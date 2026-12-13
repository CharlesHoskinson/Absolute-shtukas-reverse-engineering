"""Proposed unramified maximum. p must be prime. All arithmetic is integral."""
def blocks(f, n, m):
    """Yield (dimension, rank, multiplicity) for 0 <= 2m <= n."""
    steps = 0
    while n < (f-1)*m and n*n > f*m*(n-m):
        n, m = f*m-n, (f-1)*m-n
        steps += 1
    if n >= f*m:
        pieces = [(f,1,m), (1,0,n-f*m)]
    elif n >= (f-1)*m:
        pieces = [(f-1,1,f*m-n), (f,1,n-(f-1)*m)]
    else:
        pieces = [(n,m,1)]
    for d,r,count in pieces:
        if count:
            for _ in range(steps):
                d,r = f*(d-r)-d,d-r
            yield d,r,count


def maximum(p, f, n, rank, depth):
    """Return E_depth including the residue degree factor."""
    if p < 2 or f < 1 or not 0 <= rank <= n or n < 1 or depth < 0:
        raise ValueError('Invalid field, dimension, rank or depth')
    m = min(rank,n-rank)
    pieces = list(blocks(f,n,m))
    def cost(a):
        total = 0
        for d,r,count in pieces:
            q,b = divmod(a*r,d)
            total += count*(d*q*(q-1)//2 + q*b)
        return total
    total = 0
    for a in range(1,depth+1):
        weight = 1 if a == depth else (p-1)*p**(depth-a-1)
        total += weight*(a*m-cost(a+1)+cost(a))
    return f*total


if __name__ == '__main__':
    import sys
    if len(sys.argv) != 6:
        raise SystemExit('Usage: maximum.py PRIME DEGREE DIMENSION RANK DEPTH')
    print(maximum(*map(int,sys.argv[1:])))
