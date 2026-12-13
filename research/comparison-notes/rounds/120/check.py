"""Construct the proposed path and replay it by adjacent flag moves."""
def replay(b,s):
    assert 2*b>=3*s>0
    q=(2*b-s)//(4*s)
    m=2*b+s
    n=2*m+b
    h=b-(2*q-1)*s if q else b
    assert 3*s<=2*h<7*s and h*h<5*s*(h-s)
    w=[(i+m)%n for i in range(n)]
    labels=list(range(n))
    def promote(i,exchange=None):
        while w[i]>i+1:
            k=w[i]
            j=k-1
            left=w.index(j)
            assert left>i
            special=labels[j]==exchange
            before=w.copy() if special else None
            double=w[j]>w[k]
            w[left],w[i]=k,j
            assert double==(w[j]>w[k])
            if special:
                assert double
                assert w==[k if x==j else j if x==k else x for x in before]
                exchange=None
            else:w[j],w[k]=w[k],w[j]
            labels[j],labels[k]=labels[k],labels[j]
            assert w[i]==j
        assert w[i]==i+1 and exchange is None
    for i in range(b):
        assert labels[0]==i
        promote(0)
        assert labels[1]==m+i
        if q==0 and i<s:
            swaps=[2*b+i,b+i,None]
        elif q and (q-1)*s<=i<(2*q-1)*s:
            j,l=divmod(i,s)
            swaps=[b+i+s,b+(2*q-2-j)*s+l,None]
        elif q and (2*q-1)*s<=i<2*q*s:
            swaps=[2*b+i%s,None,None]
        else:
            swaps=[b+i,None]
        for pos,y in enumerate(swaps,1):promote(pos,y)
        z=len(swaps)+2
        assert w[:z]==list(range(1,z))+[0],(b,s,i,q,w[:z])
        w=[x-z for x in w[z:]]
        labels=labels[z:]
        if q and (q-1)*s<=i<(2*q-1)*s:
            u=(2*q-2-i//s)*s+i%s
            assert labels[w[labels.index(b+u)]]==i+s
    fixed=q*s if q else s
    assert w==list(range(fixed))+[fixed+(i+s)%h for i in range(h)],(b,s,q,w,h)
    return q

if __name__=='__main__':
    for s in range(1,7):
        for b in range((3*s+1)//2,8*s+1):replay(b,s)
    print('Every selected outgoing exchange was a double descent. All terminal permutations match.')
    from maximum import blocks, maximum
    for f in range(1,12):
        for n in range(1,85):
            for m in range(n//2+1):
                parts=list(blocks(f,n,m))
                assert all(0<=r<=d and d>0 and t>0 for d,r,t in parts)
                assert sum(d*t for d,r,t in parts)==n
                assert sum(r*t for d,r,t in parts)==m
                assert maximum(3,f,n,m,1)==(0 if f==1 else f*m)
                expected=0 if f==1 else 3*m if f==2 else 2*m+min(2*m,n-m)
                assert maximum(3,f,n,n-m,2)==f*expected
    assert maximum(2,3,5,2,4)==69
    assert maximum(2,5,27,11,4)==650
    print('Block dimensions, dual ranks, low depths and worked examples agree.')
