from search47 import *
def model(p,Z):
 I=unit(p,Z)
 i,r,s,t,a,b,c,d=np.array(Z,dtype=np.int64).T
 def inv(x):return np.array([pow(int(v),-1,p) for v in x])
 xy=[(r,a,b,-i*a*b%p),(1+s,c,d,c*d%p)]
 for l,(x,u,v,w) in enumerate(xy):
    for j,(k,m) in enumerate([(1,1),(-1,1),(1,-1),(-1,-1)]):
        e,f,g=u*k,v*m,w*k*m
        xx=(x+e*f+e*g+f*g)%p
        key=str(l)+str(j)
        for h,vv in enumerate([xx,xx-1,xx-r*r,e+f,e+g,f+g,e,f,g]):
            I[key+'x'+str(h)]=vv%p
 # all conjugates of X, J
 for k in range(16):
    ii,ss,cc,dd=[(-1)**(k>>j&1)*v for j,v in enumerate([i,s,c,d])]
    if k&2:cc=r*inv(cc)%p;dd=dd*i%p
    for j,rr in enumerate((r,-r)):
        I['X'+str(k)+'_'+str(j)]=(1+ii*rr*inv(1+ss)%p+t*dd*inv(cc)%p)%p*inv(1+ii)%p*(cc+1)%p*inv(cc*cc)%p
 return I
if __name__=='__main__':
 U,b,n,L=system(data(),model)
 solve(U,b,n)
 print('log rank',len(n)-len(binary(L)[1]))
