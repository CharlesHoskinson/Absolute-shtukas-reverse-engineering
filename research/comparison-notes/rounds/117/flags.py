from functools import cache
def rotation(n,m): return tuple((i+m)%n for i in range(n))
def step(w):
    for i,k in enumerate(w):
        if k==0: return i+1
        if k==i+1: continue
        assert k>i+1
        j=k-1
        v=tuple(x+1 if x==j else x-1 if x==k else x for x in w)
        t=v[:j]+(v[k],v[j])+v[k+1:]
        return t,v if w[j]>w[k] else None

def witness(n,m,f,limit=50000):
    # A bit records the choice at a double descent, forced moves need no bit.
    @cache
    def go(w):
        if go.cache_info().misses>limit: raise RuntimeError((n,m,f))
        while w:
            if len(w)>f and all(w[i]==i+1 for i in range(f-1)) and w[f-1]!=0:return None
            z=step(w)
            if isinstance(z,int):
                if z>f:return None
                w=tuple(i-z for i in w[z:])
                continue
            w,v=z
            if v is not None:
                for bit,nextw in (('0',w),('1',v)):
                    got=go(nextw)
                    if got is not None:return bit+got
                return None
        return ''
    try: return go(rotation(n,m))
    finally: go.cache_clear()
