"""Integer series and exact rank checks over a finite field. No height cutoff assumed."""
p=1000000007
assert all(p%k for k in range(2,31623))
for n in range(1,9):
    m=(n+1)**2-1
    def series(a,k):
        return [1]+[a*sum(d**k for d in range(1,j+1) if j%d==0)%p for j in range(1,m+1)]
    def mul(a,b):
        return [sum(a[i]*b[j-i] for i in range(j+1))%p for j in range(m+1)]
    def powers(x,b):
        t=[[1]+[0]*m]
        for _ in range(b):t.append(mul(t[-1],x))
        return t
    e=powers(series(-24,1),6*n)
    f=powers(series(240,3),n)
    g=powers(series(-504,5),n)
    basis={}
    for i in range(n+1):
        for j in range(n+1):
            row=mul(e[6*n-2*i-3*j],mul(f[i],g[j]))
            for k in range(m+1):
                if row[k]==0:continue
                if k not in basis:
                    inv=pow(row[k],-1,p)
                    basis[k]=[v*inv%p for v in row]
                    break
                row=[(v-row[k]*w)%p for v,w in zip(row,basis[k])]
    print('N',n,'w',6*n,'m',m,'rank',len(basis),'full',len(basis)==m+1)
