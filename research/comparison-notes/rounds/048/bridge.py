from roots import *
actions=json.loads((Path(__file__).resolve().parents[1]/'047/actions.txt').read_text().splitlines()[-1])
def image(x,j):
 z=(i,r,s,two,a,b,c,d)
 y=moveK(z,j)
 ii,rr,ss,t,aa,bb,cc,dd=y
 return x.eval([ii,rr*215/4,ss*215,t,aa,cc,dd],K)
def moveK(z,k):
 i,r,s,t,a,b,c,d=z
 return [(-i,r,s,t,-a,-b,c,d),(i,r,-s,t,a,b,-r/c,i*d),(i,r,s,-t,a,-b,c,d),(i,r,s,t,-a,b,c,d),(i,r,s,-t,a,b,-c,d)][k]
def bridges(X,q):
 for j,name in enumerate(['S','U','A','C','D']):
    e=-1 if j==0 else 1
    powers=[(e*k+1)%4-1 for k in actions[j][1]]
    R=image(X,j)/X**e
    for k,p in zip(powers,q):
        if k:R/=p**k
    print(name,'powers',powers,flush=True)
    Y=R.sqrt()
    assert Y is not None
    Z=Y.sqrt()
    assert Z is not None and Z**4==R
    print(name,'exact fourth root',len(str(Z)),flush=True)
    yield Z
if __name__=='__main__':list(bridges(alpha(),marked()))
